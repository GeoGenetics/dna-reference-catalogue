"""Sort the selected sequences of ONE BLAST-database volume into their chunks.

Reads, from stdin, one row per sequence of one volume: accession <tab> title
<tab> sequence (blastdbcmd -db <db>.NN -taxids ... -target_only -outfmt
'%a<tab>%t<tab>%s'), keeps the sequences selected by blast_db_select and
writes each one, as FASTA, to its chunk: <outdir>/<chunk>.fna.gz. A chunk's
raw FASTA is then the concatenation of its parts from all volumes.

Why rows, not blastdbcmd's FASTA (-outfmt %f): the database stores identical
sequences once, with all their accessions. The FASTA output prints such an
entry once, under one accession; the rows, like the listing the selection
was made from, give every accession (core_nt volume 00: 1,212,713 FASTA
records, 1,301,993 rows).

Why per volume: looking sequences up one by one (blastdbcmd -entry_batch)
reads the database's index at random, on network storage; in the first full
build, 500,000 lookups took more than 24 h. Reading each volume straight
through, all volumes in parallel, takes minutes.

Writes --counts (TSV: chunk, sequences) last, when the volume is complete.
"""

import argparse
import gzip
import os
import sys
from pathlib import Path


def read_chunks(chunks_dir):
    """accession -> chunk name, from <chunks_dir>/<chunk>.txt."""
    owner = {}
    for path in sorted(Path(chunks_dir).glob("*.txt")):
        chunk = path.stem
        with open(path) as handle:
            for line in handle:
                accession = line.strip()
                if accession:
                    owner[accession] = chunk
    return owner


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chunks", required=True, help="folder of <chunk>.txt")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()

    owner = read_chunks(args.chunks)
    if not owner:
        sys.exit(f"no selected sequences in {args.chunks}")
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for old in outdir.glob("*.fna.gz*"):  # a rerun starts clean
        old.unlink()

    writers, counts, seen = {}, {}, set()
    records = 0
    for line in sys.stdin.buffer:
        line = line.rstrip(b"\n")
        if not line:
            continue
        records += 1
        fields = line.split(b"\t")
        if len(fields) < 3:
            sys.exit(f"row {records}: expected accession, title, sequence: {line[:80]!r}")
        accession = fields[0].decode()
        chunk = owner.get(accession)
        if chunk is None or accession in seen:
            continue
        seen.add(accession)
        title, sequence = b"\t".join(fields[1:-1]), fields[-1]
        writer = writers.get(chunk)
        if writer is None:
            writer = gzip.open(outdir / f"{chunk}.fna.gz.partial", "wb", compresslevel=1)
            writers[chunk] = writer
        writer.write(b">" + fields[0] + (b" " + title if title else b"") + b"\n" + sequence + b"\n")
        counts[chunk] = counts.get(chunk, 0) + 1
    for writer in writers.values():
        writer.close()
    for chunk in writers:
        os.replace(outdir / f"{chunk}.fna.gz.partial", outdir / f"{chunk}.fna.gz")

    if records and not counts:
        # The volume has sequences of the wanted taxa, but none matched: the
        # FASTA IDs are not the accessions of the chunk lists.
        sys.exit(f"{records} sequences read, none of them selected: ID format mismatch?")
    with open(f"{args.counts}.partial", "w") as out:
        out.write("chunk\tsequences\n")
        for chunk in sorted(counts):
            out.write(f"{chunk}\t{counts[chunk]}\n")
    os.replace(f"{args.counts}.partial", args.counts)
    print(f"{records} sequences read, {sum(counts.values())} selected, "
          f"in {len(counts)} chunks", flush=True)


if __name__ == "__main__":
    main()
