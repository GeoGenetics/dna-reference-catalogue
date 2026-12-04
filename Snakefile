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


def all_raw_genomes(wildcards):
    """The raw FASTA of every selected genome of every NCBI source."""
    return [
        f"{DATA}/{source}/raw/{accession}.fna.gz"
        for source in NCBI_GENOME_SOURCES
        for accession in selected_accessions(source)
    ]


rule all:
    input:
        all_raw_genomes,