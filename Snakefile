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
BUILD = f"{config['catalogue']['output_dir']}/{VERSION}"
META = f"{BUILD}/metadata"

# Large files. With data_dir set (cluster):
#   <data_dir>/work/<version>/   genomes, filtered genomes, shards (pipeline only)
#   <data_dir>/releases/         published releases, read-only, for users
# Without (local): <output_dir>/<version>/data/ and <output_dir>/releases/
DATA_ROOT = config["catalogue"].get("data_dir", "").rstrip("/")
DATA = f"{DATA_ROOT}/work/{VERSION}" if DATA_ROOT else f"{BUILD}/data"
RELEASES = f"{DATA_ROOT}/releases" if DATA_ROOT else f"{config['catalogue']['output_dir']}/releases"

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


rule all:
    input:
        f"{RELEASE}/config.used.yaml",
        f"{RELEASE}/versions.tsv",
        f"{RELEASE}/summary.tsv",
        f"{RELEASE}/validation.tsv",
