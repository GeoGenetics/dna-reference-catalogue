# Rules for sources of type "ncbi_genomes" (assemblies from NCBI Datasets).


rule metadata_raw:
    """Download assembly metadata (JSON, no sequences) for one NCBI source."""
    output:
        jsonl=f"{META}/{{source}}.metadata_raw.jsonl.gz",
        date=f"{META}/{{source}}.METADATA_DATE",
    wildcard_constraints:
        source="|".join(NCBI_GENOME_SOURCES),
    params:
        taxon=lambda wc: SOURCES[wc.source]["taxon"],
        atypical=lambda wc: "--exclude-atypical" if SOURCES[wc.source]["exclude_atypical"] else "",
        version=lambda wc: SOURCES[wc.source]["assembly_version"],
    conda:
        "../envs/datasets.yaml"
    log:
        f"{BUILD}/logs/{{source}}.metadata_raw.log",
    shell:
        """
        datasets --version > {log}
        datasets summary genome taxon {params.taxon:q} \
            ${{NCBI_API_KEY:+--api-key "$NCBI_API_KEY"}} \
            {params.atypical} --assembly-version {params.version} \
            --as-json-lines 2>> {log} | gzip > {output.jsonl}
        date "+%Y-%m-%d" > {output.date}
        """


rule filter_metadata:
    """Apply assembly filters to the metadata (before any genome download)."""
    input:
        f"{META}/{{source}}.metadata_raw.jsonl.gz",
    output:
        jsonl=f"{META}/{{source}}.metadata_qc.jsonl.gz",
        log=f"{META}/{{source}}.filter_log.tsv",
        report=f"{META}/{{source}}.filter_report.tsv.gz",
    wildcard_constraints:
        source="|".join(NCBI_GENOME_SOURCES),
    params:
        filters=lambda wc: json.dumps(SOURCES[wc.source]["filters"]),
    shell:
        """
        python3 src/filter_metadata.py \
            --input {input} \
            --filters {params.filters:q} \
            --output {output.jsonl} \
            --log {output.log} \
            --report {output.report}
        """


rule select_best:
    """Choose one assembly per species; list species lost by the filters."""
    input:
        jsonl=f"{META}/{{source}}.metadata_qc.jsonl.gz",
        report=f"{META}/{{source}}.filter_report.tsv.gz",
        nodes=f"{TAXDUMP}/nodes.dmp",
        names=f"{TAXDUMP}/names.dmp",
        merged=f"{TAXDUMP}/merged.dmp",
    output:
        jsonl=f"{META}/{{source}}.metadata_filter.jsonl.gz",
        table=f"{META}/{{source}}.metadata_filter.tsv",
        lost=f"{META}/{{source}}.species_lost.tsv",
        log=f"{META}/{{source}}.select_log.tsv",
    wildcard_constraints:
        source="|".join(NCBI_GENOME_SOURCES),
    params:
        rank=lambda wc: SOURCES[wc.source]["select_best"]["rank"],
        refseq=lambda wc: "--prefer-refseq" if SOURCES[wc.source]["select_best"]["prefer_refseq"] else "",
    shell:
        """
        python3 src/select_best.py \
            --input {input.jsonl} \
            --filter-report {input.report} \
            --taxdump {TAXDUMP} \
            --rank {params.rank} {params.refseq} \
            --output {output.jsonl} \
            --table {output.table} \
            --species-lost {output.lost} \
            --log {output.log}
        """


checkpoint select_genomes:
    """Choose the genomes to download for this build (local subset or all)."""
    input:
        f"{META}/{{source}}.metadata_filter.tsv",
    output:
        f"{META}/{{source}}.selected.tsv",
    wildcard_constraints:
        source="|".join(NCBI_GENOME_SOURCES),
    params:
        subset=(
            f"--subset-n {config['subset']['n_genomes']} "
            f"--subset-max-genome-bp {int(config['subset']['max_genome_size_mb'] * 1e6)} "
            f"--subset-seed {config['subset']['seed']}"
            if config["subset"]["enabled"] else ""
        ),
    shell:
        """
        python3 src/select_genomes.py \
            --table {input} \
            {params.subset} \
            --selected {output}
        """