import csv
import json
import os
import sys

sys.path.insert(0, os.path.join(workflow.basedir, "src"))
from batches import batch_slice, n_batches  # noqa: E402

configfile: "config.yaml"

# Machine-specific settings (e.g. data_dir on the cluster). Not in Git:
# copy workflow/config/local.example.yaml to workflow/config/local.yaml.
# --configfile / --config on the command line still override it.
LOCAL_CONFIG = "workflow/config/local.yaml"
if os.path.exists(LOCAL_CONFIG):
    configfile: LOCAL_CONFIG

VERSION = str(config["catalogue"]["version"])
# All files of one build live together:
#   <data_dir>/builds/<version>/   metadata, taxonomy, logs, release reports,
#                                  work/<source>/ (genomes, shards, ...)
#   <data_dir>/cache/              raw downloads, shared by all builds
#   <data_dir>/releases/           published releases, read-only, for users
DATA_ROOT = config["catalogue"]["data_dir"].rstrip("/")
BUILD = f"{DATA_ROOT}/builds/{VERSION}"
META = f"{BUILD}/metadata"
DATA = f"{BUILD}/work"
CACHE = f"{DATA_ROOT}/cache"
RELEASES = f"{DATA_ROOT}/releases"

SOURCES = config["sources"]
NCBI_GENOME_SOURCES = [
    name for name, src in SOURCES.items() if src["type"] == "ncbi_genomes"
]
BLAST_DB_SOURCES = [
    name for name, src in SOURCES.items() if src["type"] == "blast_db"
]
FASTA_ARCHIVE_SOURCES = [
    name for name, src in SOURCES.items() if src["type"] == "fasta_archive"
]

# Settings each source type understands. A misspelled or misplaced setting
# (e.g. a metadata filter one level too far left) would otherwise be ignored
# without a word, so the run stops instead.
KNOWN_SETTINGS = {
    "ncbi_genomes": {"type", "taxon", "exclude_atypical", "assembly_version",
                     "sequence_report_batch_size", "sequence_report_skip_over",
                     "genome_batch_size",
                     "metadata_filters", "select_best", "sequence_filters",
                     "genome_check", "large_steps"},
    "blast_db": {"type", "database", "taxids", "metadata_filters", "chunk_size",
                 "genome_batch_size", "sequence_filters", "genome_check",
                 "large_steps"},
    "fasta_archive": {"type", "description", "archive", "archive_md5", "acc2taxid",
                      "taxid_fixes", "genome_batch_size", "sequence_filters",
                      "genome_check", "large_steps"},
}
GENOME_CHECK_SETTINGS = {"min_sequences", "min_bp", "long_contigs"}
for _name, _source in SOURCES.items():
    _unknown_check = sorted(set(_source.get("genome_check") or {}) - GENOME_CHECK_SETTINGS)
    if _unknown_check:
        raise ValueError(f"source {_name}: unknown genome_check setting(s) "
                         f"{', '.join(_unknown_check)}")
    if _source.get("type") not in KNOWN_SETTINGS:
        raise ValueError(f"source {_name}: unknown type {_source.get('type')!r}")
    _unknown = sorted(set(_source) - KNOWN_SETTINGS[_source["type"]])
    if _unknown:
        raise ValueError(f"source {_name}: unknown setting(s) {', '.join(_unknown)} "
                         f"(check spelling and indentation in the config)")

# Files of local sources (fasta_archive) are given relative to `input_dir`,
# set per machine in workflow/config/local.yaml: the repository is public
# and holds no paths of the cluster.
INPUT_DIR = config["catalogue"].get("input_dir", "")
for _name in FASTA_ARCHIVE_SOURCES:
    for _key in ("archive", "acc2taxid", "taxid_fixes"):
        _value = SOURCES[_name].get(_key)
        if _value and not os.path.isabs(_value):
            if not INPUT_DIR:
                raise ValueError(f"source {_name}: {_key} is a relative path; set "
                                 f"catalogue: input_dir in workflow/config/local.yaml")
            SOURCES[_name][_key] = os.path.join(INPUT_DIR, _value)


def large_step(source, resource, default):
    """Memory or time of the steps that hold all of a source's sequences
    (shard plan and check, sequence table): `large_steps` of the source."""
    return int(SOURCES[source].get("large_steps", {}).get(resource, default))

# Steps run on the machine where Snakemake runs, never as cluster jobs (only
# matters with an executor such as SLURM): they talk to NCBI, whose
# connections are limited (resource ncbi_connections), or they are small.
localrules:
    taxdump,
    metadata_raw,
    download_batch,
    sequence_reports_batch,
    blast_db_update,
    blast_db_metadata_raw,
    release_config,
    release_versions,
    release_summary,
    check_shards,


include: "workflow/rules/taxonomy.smk"
include: "workflow/rules/ncbi_genomes.smk"
include: "workflow/rules/blast_db.smk"
include: "workflow/rules/fasta_archive.smk"
include: "workflow/rules/sequence_filters.smk"
include: "workflow/rules/shards.smk"
include: "workflow/rules/annotation.smk"
include: "workflow/rules/release.smk"


def genomes_of(source):
    """The genomes of one source in this build, whatever the source type."""
    if SOURCES[source]["type"] == "ncbi_genomes":
        return selected_accessions(source)
    if SOURCES[source]["type"] == "blast_db":
        return blast_db_chunks(source)
    if SOURCES[source]["type"] == "fasta_archive":
        return fasta_archive_genomes(source)
    raise ValueError(f"unknown source type for {source}")


def raw_genome(source, genome):
    """The raw FASTA stage 1 delivers for one genome (input of stage 2).

    NCBI genomes come from the shared download cache: an accession.version
    never changes at NCBI, so a genome downloaded by any earlier build is
    reused, and only new or updated genomes are downloaded.
    """
    if SOURCES[source]["type"] == "ncbi_genomes":
        return f"{NCBI_CACHE}/{genome}.fna.gz"
    if SOURCES[source]["type"] == "fasta_archive":
        return f"{fasta_archive_dir(source)}/genomes/{genome}.fna.gz"
    return f"{DATA}/{source}/raw/{genome}.fna.gz"


def sequence_taxids_file(source):
    """Sources whose sequences each have their own taxID: the table giving it."""
    kind = SOURCES[source]["type"]
    if kind == "blast_db":
        return f"{META}/{source}.blast_db.passed.tsv.gz"
    if kind == "fasta_archive":
        return f"{META}/{source}.fasta_archive.passed.tsv.gz"
    return None


# Batches of genomes (src/batches.py): the unit of work of the downloads and
# of stage 2. Default size: 200 genomes; one chunk for BLAST-database sources.
def genome_batch_size(source):
    default = 200 if SOURCES[source]["type"] == "ncbi_genomes" else 1
    return int(SOURCES[source].get("genome_batch_size", default))


def genome_batches(source):
    """Batch numbers of a source (1, 2, ...), known once its genomes are chosen."""
    return list(range(1, n_batches(len(genomes_of(source)), genome_batch_size(source)) + 1))


def batch_genomes(source, batch):
    return batch_slice(genomes_of(source), int(batch), genome_batch_size(source))


def batch_done_files(source):
    """One file per finished stage-2 batch: all genomes final, indexed, checked."""
    return [f"{DATA}/{source}/batches/{b}.done.tsv" for b in genome_batches(source)]


rule all:
    input:
        f"{RELEASE}/config.used.yaml",
        f"{RELEASE}/versions.tsv",
        f"{RELEASE}/summary.tsv",
        f"{RELEASE}/validation.tsv",
        [f"{META}/{s}.genomes.tsv" for s in NCBI_GENOME_SOURCES],


# At the end of a run: say whether the build passed validation. A failed check
# does not stop the run (validation.tsv is kept, to see what is wrong), but a
# build with any FAIL cannot be published.
def report_validation():
    path = f"{RELEASE}/validation.tsv"
    if not os.path.exists(path):
        return
    with open(path) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle][1:]
    failed = [r for r in rows if r[2] != "PASS"]
    if failed:
        print(f"\nVALIDATION FAILED: {len(failed)} of {len(rows)} checks. "
              "This build cannot be published.", file=sys.stderr)
        for check, source, status, detail in failed:
            print(f"  {check} ({source}): {detail}", file=sys.stderr)
        print(f"See {path}\n", file=sys.stderr)
    else:
        print(f"\nValidation: all {len(rows)} checks PASS ({path})\n", file=sys.stderr)


onsuccess:
    report_validation()
