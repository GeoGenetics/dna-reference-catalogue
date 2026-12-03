configfile: "config.yaml"

import json

VERSION = config["catalogue"]["version"]
BUILD = f"{config['catalogue']['output_dir']}/{VERSION}"
META = f"{BUILD}/metadata"

SOURCES = config["sources"]
NCBI_GENOME_SOURCES = [
    name for name, src in SOURCES.items() if src["type"] == "ncbi_genomes"
]

include: "workflow/rules/taxonomy.smk"
include: "workflow/rules/ncbi_genomes.smk"


rule all:
    input:
        expand(f"{META}/{{source}}.metadata_filter.jsonl.gz", source=NCBI_GENOME_SOURCES),
        expand(f"{META}/{{source}}.select_log.tsv", source=NCBI_GENOME_SOURCES),