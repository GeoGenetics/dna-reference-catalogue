# STAGE 2 - sequence filters, for sources of ANY type.
#
# Starts from what stage 1 delivers: one raw FASTA per genome, at
# raw_genome(source, genome) (for NCBI sources: the shared download cache).
# Runs the filter steps listed under the source's `sequence_filters:` in
# config.yaml, in that order. Each step reads the output of the previous one:
#
#   raw FASTA
#     -> sequence_filters/{genome}/1.<first filter>.fna.gz
#     -> sequence_filters/{genome}/2.<second filter>.fna.gz  -> ...
#     -> genomes/{genome}.fas.gz (+ .fai, .gzi)   bgzipped, indexed, checked
#
# ADDING A NEW FILTER = one new rule below, named sequence_filter_<name>,
# whose output is  sequence_filters/{genome}/{step}.<name>.fna.gz
# Its input is always `step_input` and its settings are `step_settings`.
# The report of what it removed or changed is made for it by
# `sequence_filter_report`, so the new rule only has to write the FASTA.

STEP = f"{DATA}/{{source}}/sequence_filters/{{genome}}/{{step}}"


def filter_steps(source):
    """Filter names of a source, in order, e.g. ["remove_gaps", "min_length"]."""
    return [step["filter"] for step in SOURCES[source].get("sequence_filters", [])]


def step_file(source, genome, number, suffix):
    name = filter_steps(source)[number - 1]
    return f"{DATA}/{source}/sequence_filters/{genome}/{number}.{name}{suffix}"


def step_input(wildcards):
    """Input of a filter step: the raw genome, or the previous step's output."""
    number = int(wildcards.step)
    if number == 1:
        return raw_genome(wildcards.source, wildcards.genome)
    return step_file(wildcards.source, wildcards.genome, number - 1, ".fna.gz")


def step_settings(wildcards):
    """The config entry of this step (its settings)."""
    return SOURCES[wildcards.source]["sequence_filters"][int(wildcards.step) - 1]


def last_step_output(wildcards):
    n = len(filter_steps(wildcards.source))
    if n == 0:
        return raw_genome(wildcards.source, wildcards.genome)
    return step_file(wildcards.source, wildcards.genome, n, ".fna.gz")


def all_step_reports(wildcards):
    n = len(filter_steps(wildcards.source))
    return [step_file(wildcards.source, wildcards.genome, i, suffix)
            for i in range(1, n + 1) for suffix in (".summary.tsv", ".affected.tsv")]


wildcard_constraints:
    step=r"\d+",
    genome=r"[^/]+",
    filter=r"[a-z0-9_]+",


# ------------------------------------------------------------ filter steps

# Priorities: later steps first, so each genome is finished (and its
# temporary files deleted) before many new genomes are started. Without them,
# all genomes would go through step 1 first, then step 2, ..., and the
# temporary files of every genome would exist at the same time.

rule sequence_filter_remove_gaps:
    """Remove gap characters ('-', '.') from sequences (as in run.sh). Ns are kept."""
    priority: 10
    input:
        step_input,
    output:
        temp(f"{STEP}.remove_gaps.fna.gz"),
    conda:
        "../envs/seqtools.yaml"
    shell:
        # Written under a temporary name and renamed when complete (here and
        # below): a stopped run never leaves a cut-off file that looks finished.
        "seqkit seq --remove-gaps {input} -o {output}.partial.gz && mv {output}.partial.gz {output}"


rule sequence_filter_min_length:
    """Remove sequences shorter than `min_length` (as in run.sh: 1000 bp)."""
    priority: 15
    input:
        step_input,
    output:
        temp(f"{STEP}.min_length.fna.gz"),
    params:
        min_length=lambda wc: step_settings(wc)["min_length"],
    conda:
        "../envs/seqtools.yaml"
    shell:
        "seqkit seq --min-len {params.min_length} {input} -o {output}.partial.gz && mv {output}.partial.gz {output}"


# ------------------------------------------------------------ reports

rule sequence_filter_report:
    """For any filter step: which sequences it removed or changed."""
    priority: 20
    input:
        before=step_input,
        after=f"{STEP}.{{filter}}.fna.gz",
    output:
        summary=f"{STEP}.{{filter}}.summary.tsv",
        affected=f"{STEP}.{{filter}}.affected.tsv",
    conda:
        "../envs/seqtools.yaml"
    shell:
        """
        seqkit fx2tab -n -i -l {input.before} > {output.summary}.before
        seqkit fx2tab -n -i -l {input.after} > {output.summary}.after
        python3 src/sequence_filters/compare_lengths.py \
            --genome {wildcards.genome} --step {wildcards.step} --filter {wildcards.filter} \
            --before {output.summary}.before --after {output.summary}.after \
            --affected {output.affected} --summary {output.summary}
        rm {output.summary}.before {output.summary}.after
        """


# ------------------------------------------------------------ final genome

rule finalize_genome:
    """bgzip and index the filtered genome; reject it if too little is left."""
    priority: 30
    input:
        fasta=last_step_output,
        reports=all_step_reports,
    output:
        fasta=f"{DATA}/{{source}}/genomes/{{genome}}.fas.gz",
        fai=f"{DATA}/{{source}}/genomes/{{genome}}.fas.gz.fai",
        gzi=f"{DATA}/{{source}}/genomes/{{genome}}.fas.gz.gzi",
        check=f"{DATA}/{{source}}/genomes/{{genome}}.check.tsv",
    params:
        first_summary=lambda wc: step_file(wc.source, wc.genome, 1, ".summary.tsv"),
        min_sequences=lambda wc: SOURCES[wc.source]["genome_check"]["min_sequences"],
        min_bp=lambda wc: SOURCES[wc.source]["genome_check"]["min_bp"],
        # This genome's temporary FASTA files (each filter step). Deleted here,
        # as soon as the genome is final: Snakemake itself only removes temp()
        # files after the plan_shards checkpoint, i.e. after ALL genomes are
        # done, so in a full build they would pile up (terabytes). The raw
        # download stays in the cache for later builds.
        cleanup=lambda wc: " ".join(
            step_file(wc.source, wc.genome, i, ".fna.gz")
            for i in range(1, len(filter_steps(wc.source)) + 1)
        ),
    # One core: bgzip at level 1 is fast. With 2, a finalize job would wait
    # for two cores to be free at once, which never happens while 1-core
    # filter jobs keep filling every core that frees up.
    threads: 1
    conda:
        "../envs/seqtools.yaml"
    shell:
        """
        seqkit seq --line-width 60 {input.fasta} | bgzip --compress-level 1 --threads {threads} > {output.fasta}.partial
        mv {output.fasta}.partial {output.fasta}
        if [ "$(seqkit fx2tab -n {output.fasta} | wc -l)" -gt 0 ]; then
            samtools faidx {output.fasta}
        else
            # Nothing left: samtools cannot index an empty file. Write empty
            # index files; genome_check below marks the genome as FAIL.
            : > {output.fai}
            : > {output.gzi}
        fi
        python3 src/sequence_filters/genome_check.py \
            --genome {wildcards.genome} --fai {output.fai} \
            --first-step-summary {params.first_summary} \
            --min-sequences {params.min_sequences} --min-bp {params.min_bp} \
            --output {output.check}
        rm -f {params.cleanup}
        """


rule sequence_filters_source_report:
    """Collect the stage-2 reports of every genome of one source."""
    input:
        selected=f"{META}/{{source}}.selected.tsv",
        checks=lambda wc: expand(f"{DATA}/{wc.source}/genomes/{{genome}}.check.tsv",
                                 genome=genomes_of(wc.source)),
    output:
        genomes=f"{META}/{{source}}.sequence_filters.genomes.tsv",
        steps=f"{META}/{{source}}.sequence_filters.steps.tsv",
        affected=f"{META}/{{source}}.sequence_filters.affected.tsv.gz",
        log=f"{META}/{{source}}.sequence_filters.log.tsv",
    params:
        steps=lambda wc: ",".join(filter_steps(wc.source)),
    shell:
        """
        python3 src/sequence_filters/aggregate.py \
            --selected {input.selected} --data-dir {DATA}/{wildcards.source} \
            --steps-config {params.steps:q} \
            --genomes {output.genomes} --steps {output.steps} \
            --affected {output.affected} --log {output.log}
        """
