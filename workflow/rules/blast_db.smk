# STAGE 1 for BLAST-database sources (type: blast_db), e.g. NCBI's core_nt,
# built as in the v3 catalogue (run.sh):
#
#   blast_db_update        download / update the database (update_blastdb)
#   blast_db_metadata_raw  list the sequences of the wanted taxIDs (blastdbcmd)
#   blast_db_select        filters (src/metadata_filters/blast_db.py), then
#                          group the sequences into chunks (checkpoint)
#   blast_db_extract       write one raw FASTA per chunk (blastdbcmd)
#
# Like every source type, it ends by delivering what stage 2 needs:
#   metadata/{source}.selected.tsv     one row per chunk (the "genomes")
#   work/{source}/raw/{chunk}.fna.gz   one raw FASTA per chunk
# and, because each sequence has its own taxID (not one per genome):
#   metadata/{source}.blast_db.passed.tsv.gz   accession -> taxID, species

BLAST_CACHE = f"{CACHE}/blast_db"


def blast_db_dir(source):
    return f"{BLAST_CACHE}/{SOURCES[source]['database']}"


def blast_db_chunks(source):
    """Chunk names of a BLAST-database source (known after blast_db_select)."""
    selected = checkpoints.blast_db_select.get(source=source).output.selected
    with open(selected) as handle:
        return [r["accession"] for r in csv.DictReader(handle, delimiter="\t")]


rule blast_db_update:
    """Download the BLAST database, or update it if NCBI has a newer version.

    Kept in the shared cache: update_blastdb only fetches what changed.
    """
    output:
        date=f"{META}/{{source}}.METADATA_DATE",
        metadata=f"{META}/{{source}}.blastdb_metadata.json",
    wildcard_constraints:
        source="|".join(BLAST_DB_SOURCES),
    params:
        dir=lambda wc: blast_db_dir(wc.source),
        db=lambda wc: SOURCES[wc.source]["database"],
    conda:
        "../envs/blast.yaml"
    resources:
        ncbi_connections=1,
    # Highest priority: the download takes hours, so it must start first,
    # not wait for the genome downloads to free an NCBI connection.
    priority: 50
    retries: 2
    log:
        f"{BUILD}/logs/{{source}}.blast_db_update.log",
    shell:
        """
        mkdir -p {params.dir}
        # taxdb: the taxonomy names blastdbcmd reports with each sequence.
        # In the conda BLAST package the script is update_blastdb.pl.
        ( cd {params.dir} && update_blastdb.pl --source ncbi --decompress --num_threads 8 \
            {params.db} taxdb ) > {log} 2>&1
        # The database's own metadata (JSON): size, sequences, last-updated
        cp {params.dir}/{params.db}.njs {output.metadata}
        python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['last-updated'][:10])" \
            {output.metadata} > {output.date}
        """


rule blast_db_metadata_raw:
    """List accession, title, length, sequence hash and taxID of the wanted taxa (as in v3)."""
    input:
        f"{META}/{{source}}.METADATA_DATE",
    output:
        f"{META}/{{source}}.metadata_raw.tsv.gz",
    wildcard_constraints:
        source="|".join(BLAST_DB_SOURCES),
    params:
        dir=lambda wc: blast_db_dir(wc.source),
        db=lambda wc: SOURCES[wc.source]["database"],
        taxids=lambda wc: ",".join(map(str, SOURCES[wc.source]["taxids"])),
    conda:
        "../envs/blast.yaml"
    log:
        f"{BUILD}/logs/{{source}}.metadata_raw.log",
    shell:
        """
        {{
        echo -e "accession\tseq_id\ttitle\tlength\tseq_hash\ttaxid\tcommon_name\tsci_name\tblast_name\tsuperkingdom"
        BLASTDB={params.dir} blastdbcmd -db {params.dir}/{params.db} -taxids {params.taxids} \
            -target_only -outfmt $'%a\\t%i\\t%t\\t%l\\t%h\\t%T\\t%L\\t%S\\t%B\\t%K' | tr '"' "'"
        }} 2> {log} | gzip > {output}
        """


checkpoint blast_db_select:
    """Filters as in v3, then group the sequences into chunks for stage 2."""
    input:
        raw=f"{META}/{{source}}.metadata_raw.tsv.gz",
        exclude=lambda wc: [f"{META}/{s}.selected.tsv" for s in
                            SOURCES[wc.source]["metadata_filters"].get("exclude_taxa_of", [])],
        nodes=f"{TAXDUMP}/nodes.dmp",
    output:
        passed=f"{META}/{{source}}.blast_db.passed.tsv.gz",
        log=f"{META}/{{source}}.metadata_filters.log.tsv",
        selected=f"{META}/{{source}}.selected.tsv",
        chunks=directory(f"{META}/{{source}}.chunks"),
    wildcard_constraints:
        source="|".join(BLAST_DB_SOURCES),
    params:
        filters=lambda wc: json.dumps(SOURCES[wc.source]["metadata_filters"]),
        chunk_size=lambda wc: SOURCES[wc.source]["chunk_size"],
        subset=(config["subset"].get("n_sequences", 0)
                if config["subset"]["enabled"] else 0),
        seed=config["subset"]["seed"],
    shell:
        """
        python3 src/metadata_filters/blast_db.py --input {input.raw} \
            --filters {params.filters:q} --exclude-selected {input.exclude} \
            --taxdump {TAXDUMP} --source {wildcards.source} \
            --chunk-size {params.chunk_size} \
            --subset-n {params.subset} --subset-seed {params.seed} \
            --passed {output.passed} --log {output.log} \
            --selected {output.selected} --chunks {output.chunks}
        """


rule blast_db_extract:
    """Write the sequences of one chunk as a raw FASTA (end of stage 1)."""
    input:
        lambda wc: f"{checkpoints.blast_db_select.get(source=wc.source).output.chunks}/{wc.chunk}.txt",
    output:
        temp(f"{DATA}/{{source}}/raw/{{chunk}}.fna.gz"),
    wildcard_constraints:
        source="|".join(BLAST_DB_SOURCES),
        chunk=r"[^/]+_chunk\d+",
    params:
        dir=lambda wc: blast_db_dir(wc.source),
        db=lambda wc: SOURCES[wc.source]["database"],
    priority: 40
    conda:
        "../envs/blast.yaml"
    shell:
        """
        BLASTDB={params.dir} blastdbcmd -db {params.dir}/{params.db} \
            -entry_batch {input} -target_only | gzip -1 > {output}
        """
