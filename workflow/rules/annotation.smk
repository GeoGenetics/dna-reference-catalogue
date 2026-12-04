# STEP 7 - per-sequence tables, for sources of any type.
#
#   genome_headers    full FASTA headers of each PASS genome (shards keep only IDs)
#   sequence_table    joins the shard plan, the genomes' taxIDs, the headers and,
#                     for NCBI sources, NCBI's sequence reports (molecule type)
#
# Outputs per source:
#   taxonomy/ncbi/{source}.acc2taxid.gz   sequence -> taxID (as in v3)
#   metadata/{source}.sequences.tsv.gz    one row per sequence in the shards
#   metadata/{source}.organelles.tsv      mitochondrial and plastid sequences


def pass_genomes(source):
    """Genomes that passed stage 2 (known once the shards are planned)."""
    checkpoints.plan_shards.get(source=source)
    path = f"{META}/{source}.sequence_filters.genomes.tsv"
    with open(path) as handle:
        return [r["genome"] for r in csv.DictReader(handle, delimiter="\t")
                if r["status"] == "PASS"]


def annotation_inputs(wildcards):
    source = wildcards.source
    files = [f"{DATA}/{source}/genomes/{g}.headers.tsv.gz" for g in pass_genomes(source)]
    if SOURCES[source]["type"] == "ncbi_genomes":
        files += [f"{DATA}/{source}/sequence_reports/{g}.jsonl.gz" for g in pass_genomes(source)]
    return files


rule genome_headers:
    """Save the full headers of one filtered genome: sequence ID <space> description."""
    input:
        f"{DATA}/{{source}}/genomes/{{genome}}.fas.gz",
    output:
        f"{DATA}/{{source}}/genomes/{{genome}}.headers.tsv.gz",
    conda:
        "../envs/seqtools.yaml"
    shell:
        "bgzip -dc {input} | {{ grep '^>' || true; }} | sed 's/^>//' | gzip > {output}"


rule sequence_table:
    """acc2taxid, per-sequence table and organelle list of one source."""
    input:
        plan=f"{META}/{{source}}.shards.plan.tsv.gz",
        selected=f"{META}/{{source}}.selected.tsv",
        genomes=annotation_inputs,
    output:
        sequences=f"{META}/{{source}}.sequences.tsv.gz",
        acc2taxid=f"{BUILD}/taxonomy/ncbi/{{source}}.acc2taxid.gz",
        organelles=f"{META}/{{source}}.organelles.tsv",
        log=f"{META}/{{source}}.sequences.log.tsv",
    params:
        reports=lambda wc: (f"--report-dir {DATA}/{wc.source}/sequence_reports"
                            if SOURCES[wc.source]["type"] == "ncbi_genomes" else ""),
    shell:
        """
        python3 src/annotation/sequence_table.py \
            --plan {input.plan} --selected {input.selected} \
            --genome-dir {DATA}/{wildcards.source}/genomes {params.reports} \
            --sequences {output.sequences} --acc2taxid {output.acc2taxid} \
            --organelles {output.organelles} --log {output.log}
        """
