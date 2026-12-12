import csv
import json
import os
import sys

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

# Steps run on the machine where Snakemake runs, never as cluster jobs (only
# matters with an executor such as SLURM): they talk to NCBI, whose
# connections are limited (resource ncbi_connections), or they are small and
# many - the per-genome steps would be hundreds of thousands of SLURM jobs in
# a full build, each waiting longer in the queue than it runs.
localrules:
    taxdump,
    metadata_raw,
    download_genome,
    sequence_reports_batch,
    blast_db_update,
    blast_db_metadata_raw,
    sequence_filter_remove_gaps,
    sequence_filter_min_length,
    sequence_filter_report,
    finalize_genome,
    genome_headers,
    release_config,
    release_versions,
    release_summary,
    check_shards,


include: "workflow/rules/taxonomy.smk"
include: "workflow/rules/ncbi_genomes.smk"
include: "workflow/rules/blast_db.smk"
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
    raise ValueError(f"unknown source type for {source}")


def raw_genome(source, genome):
    """The raw FASTA stage 1 delivers for one genome (input of stage 2).

    NCBI genomes come from the shared download cache: an accession.version
    never changes at NCBI, so a genome downloaded by any earlier build is
    reused, and only new or updated genomes are downloaded.
    """
    if SOURCES[source]["type"] == "ncbi_genomes":
        return f"{NCBI_CACHE}/{genome}.fna.gz"
    return f"{DATA}/{source}/raw/{genome}.fna.gz"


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
