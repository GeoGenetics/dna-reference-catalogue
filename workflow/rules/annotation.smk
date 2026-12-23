# STEP 7 - per-sequence tables, for sources of any type.
#
#   (stage 2 writes each genome's full FASTA headers; shards keep only IDs)
#   sequence_table    joins the shard plan, the genomes' taxIDs, the headers and,
#                     for NCBI sources, NCBI's sequence reports (molecule type)
#
# Outputs per source:
#   taxonomy/ncbi/{source}.acc2taxid.gz   sequence -> taxID (as in v3)
#   metadata/{source}.sequences.tsv.gz    one row per sequence in the shards
#   metadata/{source}.organelles.tsv      mitochondrial and plastid sequences
#
# And, for NCBI sources, the tables users search (genome_tables):
#   metadata/{source}.genomes.tsv         the genomes in the catalogue
#   metadata/{source}.assemblies.tsv.gz   every assembly, with why it is in or out


def annotation_inputs(wildcards):
    """The genomes' headers (written by stage 2) and, for NCBI, the sequence reports."""
    source = wildcards.source
    files = batch_done_files(source)
    if SOURCES[source]["type"] == "ncbi_genomes":
        files += [f"{DATA}/{source}/sequence_reports/batch_{b}" for b in report_batches(source)]
    return files


rule sequence_table:
    """acc2taxid, per-sequence table and organelle list of one source."""
    input:
        plan=f"{META}/{{source}}.shards.plan.tsv.gz",
        selected=f"{META}/{{source}}.selected.tsv",
        genomes=annotation_inputs,
        sequence_taxids=lambda wc: [f for f in [sequence_taxids_file(wc.source)] if f],
    output:
        sequences=f"{META}/{{source}}.sequences.tsv.gz",
        acc2taxid=f"{BUILD}/taxonomy/ncbi/{{source}}.acc2taxid.gz",
        organelles=f"{META}/{{source}}.organelles.tsv",
        log=f"{META}/{{source}}.sequences.log.tsv",
    resources:
        # one genome at a time, acc2taxid sorted on disk
        mem_mb=lambda wc: large_step(wc.source, "mem_mb", 32000),
        runtime=lambda wc: large_step(wc.source, "runtime", 240),
    params:
        reports=lambda wc: (f"--report-dir {DATA}/{wc.source}/sequence_reports"
                            if SOURCES[wc.source]["type"] == "ncbi_genomes" else ""),
        # Prokaryotes have no nucleus: their chromosomes are "chromosome".
        # Label for chromosomes in NCBI's sequence reports: prokaryotes have no
        # nucleus; a virus's sequences are its genome (or its segments).
        chromosome=lambda wc: {"bacteria": "chromosome", "archaea": "chromosome",
                               "viruses": "genome"}.get(
                                   SOURCES[wc.source].get("taxon", "").lower(), "nuclear"),
        # BLAST-database and FASTA-archive sources: a taxID per sequence
        taxids=lambda wc: (f"--sequence-taxids {sequence_taxids_file(wc.source)}"
                           if sequence_taxids_file(wc.source) else ""),
    shell:
        """
        python3 src/annotation/sequence_table.py \
            --plan {input.plan} --selected {input.selected} \
            --genome-dir {DATA}/{wildcards.source}/genomes {params.reports} \
            --chromosome-label {params.chromosome} {params.taxids} \
            --sequences {output.sequences} --acc2taxid {output.acc2taxid} \
            --organelles {output.organelles} --log {output.log}
        """


rule genome_tables:
    """User-facing tables: every assembly, and the genomes in the catalogue."""
    input:
        metadata=f"{META}/{{source}}.metadata_raw.jsonl.gz",
        report=f"{META}/{{source}}.metadata_filters.report.tsv.gz",
        best=f"{META}/{{source}}.best_per_species.tsv",
        selected=f"{META}/{{source}}.selected.tsv",
        checks=f"{META}/{{source}}.sequence_filters.genomes.tsv",
        sequences=f"{META}/{{source}}.sequences.tsv.gz",
        nodes=f"{TAXDUMP}/nodes.dmp",
    output:
        assemblies=f"{META}/{{source}}.assemblies.tsv.gz",
        genomes=f"{META}/{{source}}.genomes.tsv",
    wildcard_constraints:
        source="|".join(NCBI_GENOME_SOURCES),
    params:
        rank=lambda wc: SOURCES[wc.source]["select_best"]["rank"],
    shell:
        """
        python3 src/annotation/genome_tables.py \
            --metadata {input.metadata} --filter-report {input.report} \
            --best {input.best} --selected {input.selected} \
            --genome-checks {input.checks} --sequences {input.sequences} \
            --taxdump {TAXDUMP} --rank {params.rank} \
            --assemblies {output.assemblies} --genomes {output.genomes}
        """
