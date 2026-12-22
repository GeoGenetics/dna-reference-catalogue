# STAGE 2 - sequence filters, for sources of ANY type.
#
# Starts from what stage 1 delivers: one raw FASTA per genome, at
# raw_genome(source, genome) (for NCBI sources: the shared download cache).
# Runs the filter steps listed under the source's `sequence_filters:` in
# config.yaml, in that order. Each step reads the output of the previous one:
#
#   raw FASTA
#     -> sequence_filters/{genome}/1.<first filter>.fna.gz   (+ report)
#     -> sequence_filters/{genome}/2.<second filter>.fna.gz  (+ report) -> ...
#     -> genomes/{genome}.fas.gz (+ .fai, .gzi)   bgzipped, indexed, checked
#     -> genomes/{genome}.headers.tsv.gz          full FASTA headers
#
# Genomes are processed in BATCHES (src/batches.py): one job runs all steps
# for a whole batch of genomes (src/sequence_filters/run_batch.py), on SLURM
# when the dandy-slurm profile is used. One job per genome and step meant
# hundreds of thousands of jobs in a full build, and Snakemake's own
# scheduling became the bottleneck.
#
# ADDING A NEW FILTER = one entry in FILTERS in src/sequence_filters/run_batch.py.


def filter_steps(source):
    """Filter names of a source, in order, e.g. ["remove_gaps", "min_length"]."""
    return [step["filter"] for step in SOURCES[source].get("sequence_filters", [])]


def batch_raw_inputs(wildcards):
    """What a batch needs from stage 1: its downloads (NCBI) or raw chunk files."""
    source, batch = wildcards.source, int(wildcards.batch)
    if SOURCES[source]["type"] == "ncbi_genomes":
        return [f"{DATA}/{source}/batches/{batch}.downloaded.tsv"]
    if SOURCES[source]["type"] == "fasta_archive":
        return [f"{fasta_archive_dir(source)}/genomes.tsv"]
    return [raw_genome(source, g) for g in batch_genomes(source, batch)]


def batch_filters(source):
    """The source's filter steps; for fasta_archive, first remove the sequences
    stage 1 found no valid taxID for (exclude_ids)."""
    steps = list(SOURCES[source]["sequence_filters"])
    if SOURCES[source]["type"] == "fasta_archive":
        steps = [{"filter": "exclude_ids", "dir": f"{DATA}/{source}/excluded_ids"}] + steps
    return steps


rule filter_batch:
    """Stage 2 for one batch of genomes: filters, final indexed genome, headers."""
    priority: 30
    input:
        selected=f"{META}/{{source}}.selected.tsv",
        raw=batch_raw_inputs,
    output:
        f"{DATA}/{{source}}/batches/{{batch}}.done.tsv",
    wildcard_constraints:
        batch=r"\d+",
    params:
        size=lambda wc: genome_batch_size(wc.source),
        raw=lambda wc: raw_genome(wc.source, "{genome}"),
        filters=lambda wc: json.dumps(batch_filters(wc.source)),
        min_sequences=lambda wc: SOURCES[wc.source]["genome_check"]["min_sequences"],
        min_bp=lambda wc: SOURCES[wc.source]["genome_check"]["min_bp"],
        # Stage 2 only MEASURES the long-contig fraction (min_fraction 0); the
        # threshold is applied when the reports are collected, so that a new
        # min_fraction needs only that step again, not the filtering.
        long_contigs=lambda wc: json.dumps(
            dict(SOURCES[wc.source]["genome_check"]["long_contigs"], min_fraction=0)
            if SOURCES[wc.source]["genome_check"].get("long_contigs") else {}),
        line_width=config["shards"]["line_width"],
    # Genomes of the batch processed in parallel, one core each.
    threads: 8
    # seqkit holds one whole sequence in memory: a few eukaryotes have
    # chromosomes of several Gbp, and 8 of them at once exceeded 16 GB in
    # the first full build. 32 GB, and 64 GB if a batch is retried.
    resources:
        mem_mb=lambda wc, attempt: 32000 * 2 ** (attempt - 1),
    conda:
        "../envs/seqtools.yaml"
    # A failed genome fails the batch only after the others are finished;
    # the retry skips every finished genome.
    retries: 1
    log:
        f"{BUILD}/logs/{{source}}/sequence_filters/batch_{{batch}}.log",
    shell:
        """
        python3 src/sequence_filters/run_batch.py \
            --selected {input.selected} \
            --batch {wildcards.batch} --batch-size {params.size} \
            --raw-template {params.raw:q} \
            --data-dir {DATA}/{wildcards.source} \
            --filters {params.filters:q} \
            --min-sequences {params.min_sequences} --min-bp {params.min_bp} \
            --long-contigs {params.long_contigs:q} \
            --line-width {params.line_width} --threads {threads} \
            --output {output} > {log} 2>&1
        """


rule sequence_filters_source_report:
    """Collect the stage-2 reports of every genome of one source."""
    input:
        selected=f"{META}/{{source}}.selected.tsv",
        batches=lambda wc: batch_done_files(wc.source),
    output:
        genomes=f"{META}/{{source}}.sequence_filters.genomes.tsv",
        steps=f"{META}/{{source}}.sequence_filters.steps.tsv",
        affected=f"{META}/{{source}}.sequence_filters.affected.tsv.gz",
        log=f"{META}/{{source}}.sequence_filters.log.tsv",
    resources:
        mem_mb=lambda wc: large_step(wc.source, "mem_mb", 16000),
    params:
        steps=lambda wc: ",".join(f["filter"] for f in batch_filters(wc.source)),
        min_fraction=lambda wc: (
            SOURCES[wc.source]["genome_check"].get("long_contigs") or {}).get("min_fraction", ""),
    shell:
        """
        python3 src/sequence_filters/aggregate.py \
            --selected {input.selected} --data-dir {DATA}/{wildcards.source} \
            --steps-config {params.steps:q} \
            --min-long-contig-fraction "{params.min_fraction}" \
            --genomes {output.genomes} --steps {output.steps} \
            --affected {output.affected} --log {output.log}
        """
