# STEP 8 - release summary and release-wide validation (step 9: publish).
#
# Written to <data_dir>/builds/<version>/release/:
#   config.used.yaml     the exact settings this release was built with
#   versions.tsv         pipeline commit, snapshot dates, tool versions
#   summary.tsv          key numbers of every source, step by step
#   validation.tsv       release-wide checks; the build FAILS if any check fails

RELEASE = f"{BUILD}/release"


def release_inputs(suffixes):
    return [f"{META}/{source}.{suffix}" for source in SOURCES for suffix in suffixes]


rule release_config:
    """Save the configuration exactly as used (config.yaml + any overrides)."""
    output:
        f"{RELEASE}/config.used.yaml",
    run:
        import yaml
        with open(output[0], "w") as handle:
            yaml.safe_dump(config, handle, sort_keys=False)


rule release_versions:
    """Pipeline commit, snapshot dates and tool versions of this release."""
    input:
        taxdump_date=f"{TAXDUMP}/TAXDUMP_DATE",
        metadata_dates=[f"{META}/{s}.METADATA_DATE"
                        for s in NCBI_GENOME_SOURCES + BLAST_DB_SOURCES + FASTA_ARCHIVE_SOURCES],
    output:
        f"{RELEASE}/versions.tsv",
    params:
        snakemake_version=snakemake.__version__,
        # Read if present; NOT an input, so a missing log never triggers a new download.
        datasets_logs=[f"{BUILD}/logs/{s}.metadata_raw.log" for s in NCBI_GENOME_SOURCES],
    conda:
        "../envs/seqtools.yaml"
    shell:
        """
        {{
        echo -e "item\tvalue"
        echo -e "catalogue_version\t{VERSION}"
        echo -e "pipeline_commit\t$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
        echo -e "pipeline_uncommitted_changes\t$(git status --porcelain --untracked-files=no 2>/dev/null | wc -l | tr -d ' ')"
        echo -e "taxonomy_date\t$(cat {input.taxdump_date})"
        for f in {input.metadata_dates}; do
            echo -e "metadata_date:$(basename $f .METADATA_DATE)\t$(cat $f)"
        done
        for f in {params.datasets_logs}; do
            v=$( [ -f $f ] && head -1 $f | sed 's/datasets version: //' || echo unknown )
            echo -e "datasets:$(basename $f .metadata_raw.log)\t$v"
        done
        echo -e "seqkit\t$(seqkit version | sed 's/seqkit //')"
        echo -e "samtools\t$(samtools --version | head -1 | sed 's/samtools //')"
        echo -e "htslib\t$(bgzip --version | head -1 | sed 's/.*htslib) //')"
        echo -e "snakemake\t{params.snakemake_version}"
        }} > {output}
        """


rule release_summary:
    """Key numbers of every source, from the reports the steps already wrote."""
    input:
        release_inputs(["selected.tsv", "sequence_filters.log.tsv",
                        "shards.summary.tsv", "sequences.log.tsv"]),
    output:
        f"{RELEASE}/summary.tsv",
    params:
        sources=",".join(f"{name}:{src['type']}" for name, src in SOURCES.items()),
    shell:
        "python3 src/release/summarise.py --build {BUILD} --sources {params.sources} --output {output}"


rule validate_release:
    """Release-wide checks. Always writes validation.tsv, also when a check
    fails (then the build cannot be published, and the end of the run says so).
    """
    input:
        release_inputs(["shards.summary.tsv", "sequence_filters.log.tsv"]),
        [f"{BUILD}/taxonomy/ncbi/{s}.acc2taxid.gz" for s in SOURCES],
        f"{TAXDUMP}/nodes.dmp",
    output:
        f"{RELEASE}/validation.tsv",
    params:
        sources=",".join(SOURCES),
        max_bytes=MAX_BYTES,
        max_sequences=config["shards"]["max_sequences"],
        line_width=config["shards"]["line_width"],
    shell:
        """
        python3 src/release/validate.py --build {BUILD} --data-dir {DATA} --sources {params.sources} \
            --taxdump {TAXDUMP} --max-bytes {params.max_bytes} \
            --max-sequences {params.max_sequences} --line-width {params.line_width} \
            --output {output}
        """


# STEP 9 - publish a validated release for users. NOT part of "all": run it
# on purpose, with a release name, e.g.
#   snakemake publish --config 'catalogue={"version": "2027-06"}'
# Writes <releases>/<version>/ (read-only) and points <releases>/latest at it.
rule publish:
    """Copy (hard-link) shards, genomes, acc2taxid, taxdump, tables and reports into a read-only release."""
    localrule: True
    input:
        reports=[f"{RELEASE}/{name}" for name in
                 ("versions.tsv", "summary.tsv", "validation.tsv", "config.used.yaml")],
        acc2taxid=[f"{BUILD}/taxonomy/ncbi/{s}.acc2taxid.gz" for s in SOURCES],
        sequences=[f"{META}/{s}.sequences.tsv.gz" for s in SOURCES],
        genome_checks=[f"{META}/{s}.sequence_filters.genomes.tsv" for s in SOURCES],
        genomes=[f"{META}/{s}.genomes.tsv" for s in NCBI_GENOME_SOURCES],
        taxdump=rules.taxdump.output,
    output:
        f"{RELEASE}/published.tsv",
    params:
        sources=",".join(f"{name}:{src['type']}" for name, src in SOURCES.items()),
    shell:
        """
        python3 src/release/publish.py --version {VERSION} --build {BUILD} \
            --data-dir {DATA} --taxdump {TAXDUMP} --sources {params.sources} \
            --releases {RELEASES} --record {output}
        """
