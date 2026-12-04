configfile: "config.yaml"

import csv
import json

VERSION = config["catalogue"]["version"]
BUILD = f"{config['catalogue']['output_dir']}/{VERSION}"
META = f"{BUILD}/metadata"
DATA = f"{BUILD}/data"

SOURCES = config["sources"]
NCBI_GENOME_SOURCES = [
    name for name, src in SOURCES.items() if src["type"] == "ncbi_genomes"
]

include: "workflow/rules/taxonomy.smk"
include: "workflow/rules/ncbi_genomes.smk"
include: "workflow/rules/sequence_filters.smk"
include: "workflow/rules/shards.smk"
include: "workflow/rules/annotation.smk"


def genomes_of(source):
    """The genomes of one source in this build, whatever the source type."""
    if SOURCES[source]["type"] == "ncbi_genomes":
        return selected_accessions(source)
    raise ValueError(f"unknown source type for {source}")


rule all:
    input:
        expand(f"{META}/{{source}}.shards.summary.tsv", source=SOURCES),
        expand(f"{META}/{{source}}.sequences.log.tsv", source=SOURCES),
