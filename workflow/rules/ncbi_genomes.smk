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