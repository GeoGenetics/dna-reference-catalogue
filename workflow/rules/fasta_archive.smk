# STAGE 1 for sources of type "fasta_archive": a collection of FASTA files
# (one per sample or genome) delivered as a tar.gz, possibly split into
# parts, with an acc2taxid giving each sequence its taxID. E.g. PhyloNorway.
#
#   fasta_archive_unpack   check the archive's MD5; one gzipped FASTA per
#                          genome into the shared cache; index every sequence
#   fasta_archive_select   taxIDs for every sequence (acc2taxid, fixes, merged
#                          taxIDs), choose the genomes (checkpoint)
#
# Like every source type, it ends by delivering what stage 2 needs:
#   metadata/{source}.selected.tsv     one row per genome
#   <cache>/fasta_archive/{source}/{md5}/genomes/{genome}.fna.gz
# and, because each sequence has its own taxID:
#   metadata/{source}.fasta_archive.passed.tsv.gz   sequence -> taxID, species
# Sequences without a valid taxID are removed in stage 2 by its first step,
# exclude_ids (lists in work/{source}/excluded_ids/), and so are reported there.

import glob

FASTA_ARCHIVE_CACHE = f"{CACHE}/fasta_archive"


def fasta_archive_dir(source):
    """Cache folder of one archive version: a new archive (MD5) gets a new folder."""
    return f"{FASTA_ARCHIVE_CACHE}/{source}/{SOURCES[source]['archive_md5']}"


def fasta_archive_parts(source):
    parts = sorted(glob.glob(SOURCES[source]["archive"]))
    if not parts:
        raise ValueError(f"source {source}: no files match archive: {SOURCES[source]['archive']}")
    return parts


def fasta_archive_genomes(source):
    """Genomes of a fasta_archive source (known after fasta_archive_select)."""
    selected = checkpoints.fasta_archive_select.get(source=source).output.selected
    with open(selected) as handle:
        return [r["accession"] for r in csv.DictReader(handle, delimiter="\t")]


rule fasta_archive_unpack:
    """Unpack the archive into the cache (once per archive version), checking its MD5."""
    input:
        parts=lambda wc: fasta_archive_parts(wc.source),
    output:
        manifest=f"{FASTA_ARCHIVE_CACHE}/{{source}}/{{md5}}/genomes.tsv",
        index=f"{FASTA_ARCHIVE_CACHE}/{{source}}/{{md5}}/sequences.tsv.gz",
        date=f"{FASTA_ARCHIVE_CACHE}/{{source}}/{{md5}}/ARCHIVE_DATE",
    wildcard_constraints:
        source="|".join(FASTA_ARCHIVE_SOURCES) or "NONE",
        md5=r"[0-9a-f]{32}",
    params:
        outdir=lambda wc, output: os.path.dirname(output.manifest),
    log:
        f"{BUILD}/logs/{{source}}.fasta_archive_unpack.{{md5}}.log",
    shell:
        """
        python3 src/fasta_archive/unpack.py --parts {input.parts} --md5 {wildcards.md5} \
            --outdir {params.outdir} --index {output.index} \
            --manifest {output.manifest} --date {output.date} > {log} 2>&1
        """


checkpoint fasta_archive_select:
    """taxID of every sequence, then the genomes with at least one sequence kept."""
    input:
        index=lambda wc: f"{fasta_archive_dir(wc.source)}/sequences.tsv.gz",
        date=lambda wc: f"{fasta_archive_dir(wc.source)}/ARCHIVE_DATE",
        acc2taxid=lambda wc: SOURCES[wc.source]["acc2taxid"],
        fixes=lambda wc: SOURCES[wc.source].get("taxid_fixes", []),
        nodes=f"{TAXDUMP}/nodes.dmp",
    output:
        passed=f"{META}/{{source}}.fasta_archive.passed.tsv.gz",
        excluded=directory(f"{DATA}/{{source}}/excluded_ids"),
        selected=f"{META}/{{source}}.selected.tsv",
        changes=f"{META}/{{source}}.taxid_changes.tsv",
        log=f"{META}/{{source}}.metadata_filters.log.tsv",
        date=f"{META}/{{source}}.METADATA_DATE",
    wildcard_constraints:
        source="|".join(FASTA_ARCHIVE_SOURCES) or "NONE",
    params:
        fixes=lambda wc, input: f"--taxid-fixes {input.fixes}" if input.fixes else "",
        # GNU sort's buffer: half of the job's memory (on SLURM, the job may
        # not use more than it asked for, whatever the node has).
        sort_memory=lambda wc, resources: f"{max(getattr(resources, 'mem_mb', 4000) // 2, 500)}M",
        subset=(f"--subset-n {config['subset']['n_genomes']} --subset-seed {config['subset']['seed']}"
                if config["subset"]["enabled"] else ""),
    threads: 8
    shell:
        """
        python3 src/fasta_archive/assign_taxids.py --index {input.index} \
            --acc2taxid {input.acc2taxid} {params.fixes} --taxdump {TAXDUMP} \
            {params.subset} --threads {threads} --sort-memory {params.sort_memory} \
            --passed {output.passed} --excluded {output.excluded} \
            --selected {output.selected} --taxid-changes {output.changes} \
            --log {output.log}
        cp {input.date} {output.date}
        """
