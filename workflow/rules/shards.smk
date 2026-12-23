# STEP 6 - shards, built separately for each source.
#
# The unit of computation on the cluster. Every shard must stay below the
# alignment program's limits (config `shards:`):
#   uncompressed FASTA < max_fasta_gb, and < max_sequences sequences.
#
#   plan_shards (checkpoint)   all sequences of the PASS genomes, shuffled
#                              with a fixed seed, assigned to shards
#   build_shard (one job per shard)   pulls its sequences out of the indexed
#                              genomes, bgzips and indexes the shard
#   check_shards               every sequence in exactly one shard, limits kept

SHARD_DIR = f"{DATA}/{{source}}/shards"
MAX_BYTES = int(config["shards"]["max_fasta_gb"] * 1e9)


def pass_genome_files(wildcards):
    """All genomes of the source final and indexed: every stage-2 batch done."""
    return batch_done_files(wildcards.source)


def shard_numbers(source):
    """Shard numbers of a source, from the plan_shards checkpoint."""
    path = checkpoints.plan_shards.get(source=source).output.shards
    with open(path) as handle:
        return [row["shard"] for row in csv.DictReader(handle, delimiter="\t")]


def all_shard_files(wildcards):
    numbers = shard_numbers(wildcards.source)
    return [f"{DATA}/{wildcards.source}/shards/{wildcards.source}.{n}{suffix}"
            for n in numbers for suffix in (".fas.gz.fai", ".stats.tsv")]


checkpoint plan_shards:
    """Assign every sequence of the source's PASS genomes to a shard, at random."""
    input:
        report=f"{META}/{{source}}.sequence_filters.genomes.tsv",
        genomes=pass_genome_files,
    output:
        plan=f"{META}/{{source}}.shards.plan.tsv.gz",
        shards=f"{META}/{{source}}.shards.tsv",
    resources:
        mem_mb=lambda wc: large_step(wc.source, "mem_mb", 32000),
        runtime=lambda wc: large_step(wc.source, "runtime", 60),
    params:
        max_bytes=MAX_BYTES,
        max_sequences=config["shards"]["max_sequences"],
        line_width=config["shards"]["line_width"],
        seed=config["shards"]["seed"],
    shell:
        """
        python3 src/shards/plan_shards.py \
            --genomes-report {input.report} \
            --genome-dir {DATA}/{wildcards.source}/genomes \
            --max-bytes {params.max_bytes} \
            --max-sequences {params.max_sequences} \
            --line-width {params.line_width} \
            --seed {params.seed} \
            --plan {output.plan} \
            --shards {output.shards}
        """


rule build_shard:
    """Write one shard (bgzipped FASTA) and index it."""
    input:
        plan=f"{META}/{{source}}.shards.plan.tsv.gz",
        genomes=pass_genome_files,
    output:
        fasta=f"{SHARD_DIR}/{{source}}.{{shard}}.fas.gz",
        fai=f"{SHARD_DIR}/{{source}}.{{shard}}.fas.gz.fai",
        gzi=f"{SHARD_DIR}/{{source}}.{{shard}}.fas.gz.gzi",
        stats=f"{SHARD_DIR}/{{source}}.{{shard}}.stats.tsv",
    wildcard_constraints:
        shard=r"\d+",
    params:
        max_bytes=MAX_BYTES,
        max_sequences=config["shards"]["max_sequences"],
        line_width=config["shards"]["line_width"],
    # PhyloNorway's shards (16 M short sequences each) take 3 to over 10 h;
    # the other sources' minutes. 4 h, or the source's large_steps runtime.
    resources:
        runtime=lambda wc: large_step(wc.source, "runtime", 240),
    threads: 4
    conda:
        "../envs/seqtools.yaml"
    log:
        f"{BUILD}/logs/{{source}}/shards/{{source}}.{{shard}}.log",
    shell:
        """
        python3 src/shards/build_shard.py \
            --plan {input.plan} --shard {wildcards.shard} \
            --genome-dir {DATA}/{wildcards.source}/genomes \
            --line-width {params.line_width} \
            --max-bytes {params.max_bytes} --max-sequences {params.max_sequences} \
            --threads {threads} \
            --output {output.fasta} --stats {output.stats} 2> {log}
        samtools faidx {output.fasta} 2>> {log}
        """


rule check_shards:
    """Every planned sequence in exactly one shard; every shard within the limits."""
    input:
        plan=f"{META}/{{source}}.shards.plan.tsv.gz",
        shards=f"{META}/{{source}}.shards.tsv",
        files=all_shard_files,
    output:
        f"{META}/{{source}}.shards.summary.tsv",
    resources:
        # one shard's IDs (up to 16.7 M) at a time
        mem_mb=lambda wc: large_step(wc.source, "mem_mb", 16000),
        runtime=lambda wc: large_step(wc.source, "runtime", 60),
    params:
        max_bytes=MAX_BYTES,
        max_sequences=config["shards"]["max_sequences"],
    shell:
        """
        python3 src/shards/check_shards.py \
            --plan {input.plan} --shards {input.shards} \
            --shard-dir {DATA}/{wildcards.source}/shards --source {wildcards.source} \
            --max-bytes {params.max_bytes} --max-sequences {params.max_sequences} \
            --summary {output}
        """
