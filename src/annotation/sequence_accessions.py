"""All sequence accessions of a source's genomes: NCBI's reports and the genomes' own IDs.

Each genome's sequence report lists every one of its sequences (chromosomes,
scaffolds, mitochondrion, plastid, ...) with both its GenBank and its RefSeq
accession. With --genomes and --genome-dir, the sequence IDs of every
genome that passed stage 2 (its .fai) are added too, so a genome without a
report (none from NCBI, or skipped for its size) is covered as well.
Writes the union, one per line, sorted (gzip).

Used by BLAST-database sources (core_nt, filter exclude_sequences_of): a
sequence already in the catalogue as part of a genome must not come in a
second time from core_nt, possibly under another taxID (the first full build
had 30 such organelle records: the assembly's taxID in wgs_eukaryota, the
record's own taxID, e.g. a subspecies, in core_nt).
"""

import argparse
import gzip
import json
import os
import subprocess
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", nargs="+", required=True,
                        help="sequence report batch folders (<accession>.jsonl.gz inside)")
    parser.add_argument("--genomes", default="",
                        help="stage-2 genome table (genome, status): passed genomes' IDs are added")
    parser.add_argument("--genome-dir", default="", help="folder of <genome>.fas.gz.fai")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    # Only genomes that passed stage 2 are in the catalogue: a rejected one's
    # sequences stay available from core_nt.
    passed = None
    if args.genomes:
        with open(args.genomes) as handle:
            header = handle.readline().rstrip("\n").split("\t")
            g, st = header.index("genome"), header.index("status")
            passed = [f[g] for f in (l.rstrip("\n").split("\t") for l in handle)
                      if f[st] == "PASS"]

    # Tens of millions of IDs: sorted and made unique by `sort` on disk, not
    # held in memory (the eukaryote test build ran out of 16 GB).
    partial = f"{args.output}.partial"
    tmpdir = os.path.dirname(os.path.abspath(args.output))
    sorter = subprocess.Popen(["sort", "-u", "-S", "2G", "-T", tmpdir],
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
                              env=dict(os.environ, LC_ALL="C"))
    genomes = written = 0
    keep = set(passed) if passed is not None else None
    for folder in args.reports:
        for path in sorted(Path(folder).glob("*.jsonl.gz")):
            if keep is not None and path.name[:-len(".jsonl.gz")] not in keep:
                continue
            genomes += 1
            with gzip.open(path, "rt") as handle:
                for line in handle:
                    if not line.strip():
                        continue
                    r = json.loads(line)
                    for key in ("genbank_accession", "refseq_accession"):
                        if r.get(key):
                            sorter.stdin.write(r[key] + "\n")
                            written += 1
    for genome in passed or []:
        with open(Path(args.genome_dir) / f"{genome}.fas.gz.fai") as fai:
            for row in fai:
                sorter.stdin.write(row.split("\t", 1)[0] + "\n")
                written += 1
    sorter.stdin.close()

    unique = 0
    with gzip.open(partial, "wt", compresslevel=1) as out:
        for accession in sorter.stdout:
            out.write(accession)
            unique += 1
    if sorter.wait() != 0:
        sys.exit("sort failed")
    if not unique:
        sys.exit("no sequence accessions found")
    os.replace(partial, args.output)
    print(f"{genomes} genome reports, {len(passed or [])} passed genomes' IDs; "
          f"{unique} sequence accessions ({written} before removing duplicates)", flush=True)

if __name__ == "__main__":
    main()
