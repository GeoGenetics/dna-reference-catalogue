import csv
import json
import os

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

include: "workflow/rules/taxonomy.smk"
include: "workflow/rules/ncbi_genomes.smk"
include: "workflow/rules/sequence_filters.smk"
include: "workflow/rules/shards.smk"
include: "workflow/rules/annotation.smk"
include: "workflow/rules/release.smk"


def genomes_of(source):
    """The genomes of one source in this build, whatever the source type."""
    if SOURCES[source]["type"] == "ncbi_genomes":
        return selected_accessions(source)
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
