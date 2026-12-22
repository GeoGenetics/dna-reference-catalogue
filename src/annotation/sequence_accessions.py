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

    accessions = set()
    genomes = 0
    for folder in args.reports:
        for path in sorted(Path(folder).glob("*.jsonl.gz")):
            genomes += 1
            with gzip.open(path, "rt") as handle:
                for line in handle:
                    if not line.strip():
                        continue
                    r = json.loads(line)
                    for key in ("genbank_accession", "refseq_accession"):
                        if r.get(key):
                            accessions.add(r[key])
    from_reports = len(accessions)
    passed = 0
    if args.genomes:
        with open(args.genomes) as handle:
            header = handle.readline().rstrip("\n").split("\t")
            g, st = header.index("genome"), header.index("status")
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if fields[st] != "PASS":
                    continue
                passed += 1
                with open(Path(args.genome_dir) / f"{fields[g]}.fas.gz.fai") as fai:
                    for row in fai:
                        accessions.add(row.split("\t", 1)[0])
    if not accessions:
        sys.exit("no sequence accessions found")

    partial = f"{args.output}.partial"
    with gzip.open(partial, "wt", compresslevel=1) as out:
        for accession in sorted(accessions):
            out.write(accession + "\n")
    os.replace(partial, args.output)
    print(f"{genomes} genome reports ({from_reports} accessions), {passed} passed genomes' IDs; "
          f"{len(accessions)} sequence accessions in all", flush=True)


if __name__ == "__main__":
    main()
