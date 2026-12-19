"""All sequence accessions of a source's selected genomes, from NCBI's sequence reports.

Each genome's sequence report lists every one of its sequences (chromosomes,
scaffolds, mitochondrion, plastid, ...) with both its GenBank and its RefSeq
accession. Writes the union of both, one per line, sorted (gzip).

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
    if not accessions:
        sys.exit("no sequence accessions found in the reports")

    partial = f"{args.output}.partial"
    with gzip.open(partial, "wt", compresslevel=1) as out:
        for accession in sorted(accessions):
            out.write(accession + "\n")
    os.replace(partial, args.output)
    print(f"{genomes} genome reports, {len(accessions)} sequence accessions", flush=True)


if __name__ == "__main__":
    main()
