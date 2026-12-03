"""Choose the genomes for this build.

Full release: every genome from the best-per-species table.
Local test (--subset-n > 0): a random but reproducible sample of
genomes no larger than --subset-max-genome-bp.

Output
  --selected  TSV: one row per genome to download
"""

import argparse
import csv
import random

COLUMNS = ["accession", "organism_name", "tax_id", "species_taxid", "total_sequence_length"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", required=True, help="best-per-species table (TSV)")
    parser.add_argument("--subset-n", type=int, default=0, help="0 = no subset")
    parser.add_argument("--subset-max-genome-bp", type=int, default=0)
    parser.add_argument("--subset-seed", type=int, default=12345)
    parser.add_argument("--selected", required=True)
    args = parser.parse_args()

    with open(args.table) as handle:
        genomes = list(csv.DictReader(handle, delimiter="\t"))

    if args.subset_n > 0:
        small = [g for g in genomes
                 if int(g["total_sequence_length"]) <= args.subset_max_genome_bp]
        small.sort(key=lambda g: g["accession"])  # same input order every time
        n = min(args.subset_n, len(small))
        genomes = random.Random(args.subset_seed).sample(small, n)

    genomes.sort(key=lambda g: g["accession"])
    with open(args.selected, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(COLUMNS)
        for g in genomes:
            writer.writerow([g[c] for c in COLUMNS])


if __name__ == "__main__":
    main()