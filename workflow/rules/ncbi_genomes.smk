# Rules for sources of type "ncbi_genomes" (assemblies from NCBI Datasets).
#
# STAGE 1 - from NCBI metadata to the raw genomes:
#   metadata_raw -> filter_metadata -> select_best -> select_genomes
#   -> download_batch (one job per batch of genomes, see src/batches.py)
# Nothing but metadata is downloaded until select_genomes has run.
#
# Like every source type, it ends by delivering the two things stage 2 needs:
#   metadata/{source}.selected.tsv          the genomes in this build
#   <data_dir>/cache/ncbi_genomes/{accession}.fna.gz
#                                           one raw FASTA per genome, kept
#                                           and reused by later builds

NCBI_CACHE = f"{CACHE}/ncbi_genomes"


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
    # Large sources (bacteria: millions of assemblies) stream for a long time;
    # a dropped connection fails the job, so try again.
    retries: 2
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
    """STAGE 1: apply metadata filters to NCBI assembly metadata (before any download)."""
    input:
        metadata=f"{META}/{{source}}.metadata_raw.jsonl.gz",
        # taxIDs newer than the build's taxonomy are dropped (see ncbi.py)
        nodes=f"{TAXDUMP}/nodes.dmp",
    output:
        passed=f"{META}/{{source}}.metadata_filters.passed.jsonl.gz",
        log=f"{META}/{{source}}.metadata_filters.log.tsv",
        report=f"{META}/{{source}}.metadata_filters.report.tsv.gz",
    wildcard_constraints:
        source="|".join(NCBI_GENOME_SOURCES),
    params:
        filters=lambda wc: json.dumps(SOURCES[wc.source]["metadata_filters"]),
    shell:
        """
        python3 src/metadata_filters/ncbi.py \
            --input {input.metadata} \
            --filters {params.filters:q} \
            --taxdump {TAXDUMP} \
            --output {output.passed} \
            --log {output.log} \
            --report {output.report}
        """


rule select_best:
    """Choose one assembly per species; list species lost by the metadata filters."""
    input:
        passed=f"{META}/{{source}}.metadata_filters.passed.jsonl.gz",
        report=f"{META}/{{source}}.metadata_filters.report.tsv.gz",
        nodes=f"{TAXDUMP}/nodes.dmp",
        names=f"{TAXDUMP}/names.dmp",
        merged=f"{TAXDUMP}/merged.dmp",
    output:
        jsonl=f"{META}/{{source}}.best_per_species.jsonl.gz",
        table=f"{META}/{{source}}.best_per_species.tsv",
        lost=f"{META}/{{source}}.species_lost.tsv",
        log=f"{META}/{{source}}.best_per_species.log.tsv",
    wildcard_constraints:
        source="|".join(NCBI_GENOME_SOURCES),
    params:
        rank=lambda wc: SOURCES[wc.source]["select_best"]["rank"],
        refseq=lambda wc: "--prefer-refseq" if SOURCES[wc.source]["select_best"]["prefer_refseq"] else "",
    shell:
        """
        python3 src/select_best.py \
            --input {input.passed} \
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
        f"{META}/{{source}}.best_per_species.tsv",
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


def selected_accessions(source):
    """Accessions chosen by the select_genomes checkpoint for one source."""
    path = checkpoints.select_genomes.get(source=source).output[0]
    with open(path) as handle:
        return [row["accession"] for row in csv.DictReader(handle, delimiter="\t")]


rule download_batch:
    """Download one batch of selected genomes into the shared cache (end of stage 1).

    Genomes already in the cache (from any earlier build) are skipped. Each
    download is atomic, so the cache never holds a partial file.
    """
    input:
        f"{META}/{{source}}.selected.tsv",
    output:
        f"{DATA}/{{source}}/batches/{{batch}}.downloaded.tsv",
    wildcard_constraints:
        source="|".join(NCBI_GENOME_SOURCES),
        batch=r"\d+",
    params:
        size=lambda wc: genome_batch_size(wc.source),
    # Highest priority: downloads are limited by ncbi_connections anyway, and
    # must keep running while the filters are busy.
    priority: 40
    conda:
        "../envs/datasets.yaml"
    resources:
        ncbi_connections=1,
    retries: 2
    log:
        f"{BUILD}/logs/download/{{source}}.batch_{{batch}}.log",
    shell:
        """
        python3 src/download_batch.py --selected {input} \
            --batch {wildcards.batch} --batch-size {params.size} \
            --cache {NCBI_CACHE} --output {output} > {log} 2>&1
        """


def report_batches(source):
    """Batch numbers for the sequence reports of one source (1, 2, ...)."""
    size = SOURCES[source].get("sequence_report_batch_size", 200)
    n = len(selected_accessions(source))
    return list(range(1, (n + size - 1) // size + 1))


rule sequence_reports_batch:
    """NCBI's sequence reports for one batch of genomes, in ONE request (metadata only).

    Split into one file per genome. Batches run as soon as the genomes are
    selected, alongside the downloads.
    """
    input:
        selected=f"{META}/{{source}}.selected.tsv",
        table=f"{META}/{{source}}.best_per_species.tsv",
    output:
        directory(f"{DATA}/{{source}}/sequence_reports/batch_{{batch}}"),
    wildcard_constraints:
        source="|".join(NCBI_GENOME_SOURCES),
        batch=r"\d+",
    params:
        size=lambda wc: SOURCES[wc.source].get("sequence_report_batch_size", 200),
        skip_over=lambda wc: SOURCES[wc.source].get("sequence_report_skip_over", 0),
    conda:
        "../envs/datasets.yaml"
    resources:
        ncbi_connections=1,
    retries: 3
    log:
        f"{BUILD}/logs/{{source}}/sequence_reports/batch_{{batch}}.log",
    shell:
        """
        python3 src/sequence_reports.py --selected {input.selected} \
            --table {input.table} --skip-over {params.skip_over} \
            --batch {wildcards.batch} --batch-size {params.size} \
            --outdir {output} > {log} 2>&1
        """


rule sequence_accessions:
    """Every sequence accession (GenBank and RefSeq) of a source's genomes.

    For BLAST-database sources' filter exclude_sequences_of: a sequence that
    is part of a genome in the catalogue is not taken again from core_nt.
    From the NCBI reports (GenBank and RefSeq accession of each sequence) and
    from the passed genomes' own sequence IDs, which also covers the genomes
    without a report.
    """
    input:
        reports=lambda wc: [f"{DATA}/{wc.source}/sequence_reports/batch_{b}"
                            for b in report_batches(wc.source)],
        genomes=f"{META}/{{source}}.sequence_filters.genomes.tsv",
    output:
        f"{META}/{{source}}.sequence_accessions.txt.gz",
    wildcard_constraints:
        source="|".join(NCBI_GENOME_SOURCES),
    log:
        f"{BUILD}/logs/{{source}}.sequence_accessions.log",
    shell:
        """
        python3 src/annotation/sequence_accessions.py --reports {input.reports} \\
            --genomes {input.genomes} --genome-dir {DATA}/{wildcards.source}/genomes \\
            --output {output} > {log} 2>&1
        """
