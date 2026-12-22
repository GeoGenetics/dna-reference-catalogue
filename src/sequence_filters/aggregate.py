"""Collect the stage-2 reports of all genomes of one source.

Reads the per-genome files from the source's data folder (rather than
from the command line, which would be too long for thousands of genomes).

With --min-long-contig-fraction X, a genome that passed stage 2 but has
less than X of its bases in long sequences (long_contig_fraction, measured
by genome_check.py) is set to FAIL:long_contig_fraction here. So a new X
needs only this step again (--forcerun sequence_filters_source_report),
not the filtering of every genome; the shards and tables follow.

Outputs
  --genomes   TSV: one row per genome (before/after, PASS or FAIL reason)
  --steps     TSV: one row per genome and filter step
  --affected  TSV.gz: every sequence removed or changed, with the step
  --log       TSV: totals
"""

import argparse
import csv
import gzip
from pathlib import Path


def rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected", required=True, help="genomes of this source (TSV)")
    parser.add_argument("--data-dir", required=True, help="data/<source>")
    parser.add_argument("--steps-config", required=True, help="filter names in order, comma-separated")
    parser.add_argument("--genomes", required=True)
    parser.add_argument("--steps", required=True)
    parser.add_argument("--affected", required=True)
    parser.add_argument("--log", required=True)
    parser.add_argument("--min-long-contig-fraction", default="",
                        help="genomes below it fail (empty: no threshold)")
    args = parser.parse_args()

    data = Path(args.data_dir)
    steps = [s for s in args.steps_config.split(",") if s]
    genomes = [r["accession"] for r in rows(args.selected)]

    genome_rows, step_rows = [], []
    # Level 1: this list can hold hundreds of millions of rows (fragmented
    # genomes); the default level 9 made writing it take hours.
    with gzip.open(args.affected, "wt", compresslevel=1) as affected:
        affected.write("genome\tstep\tfilter\tsequence_id\tlength_before\tlength_after\taction\n")
        for genome in genomes:
            genome_rows += rows(data / "genomes" / f"{genome}.check.tsv")
            for number, name in enumerate(steps, start=1):
                prefix = data / "sequence_filters" / genome / f"{number}.{name}"
                step_rows += rows(f"{prefix}.summary.tsv")
                with open(f"{prefix}.affected.tsv") as handle:
                    next(handle)
                    affected.writelines(handle)

    rejected_short = 0
    if args.min_long_contig_fraction != "":
        threshold = float(args.min_long_contig_fraction)
        for r in genome_rows:
            if r["status"] != "PASS":
                continue
            if not r.get("long_contig_fraction"):
                raise SystemExit(f"{r['genome']}: no long_contig_fraction measured; run stage 2 "
                                 "again with genome_check long_contigs set")
            if float(r["long_contig_fraction"]) < threshold:
                r["status"] = "FAIL:long_contig_fraction"
                rejected_short += 1

    for path, table in ((args.genomes, genome_rows), (args.steps, step_rows)):
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(table[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(table)

    passed = [r for r in genome_rows if r["status"] == "PASS"]
    with open(args.log, "w") as log:
        log.write("metric\tvalue\n")
        log.write(f"genomes\t{len(genome_rows)}\n")
        log.write(f"genomes_passed\t{len(passed)}\n")
        log.write(f"genomes_failed\t{len(genome_rows) - len(passed)}\n")
        if args.min_long_contig_fraction != "":
            log.write(f"genomes_failed_long_contig_fraction\t{rejected_short}\n")
        log.write(f"sequences_raw\t{sum(int(r['sequences_raw']) for r in genome_rows)}\n")
        log.write(f"bp_raw\t{sum(int(r['bp_raw']) for r in genome_rows)}\n")
        log.write(f"sequences_final_passed\t{sum(int(r['sequences_final']) for r in passed)}\n")
        log.write(f"bp_final_passed\t{sum(int(r['bp_final']) for r in passed)}\n")
        for number, name in enumerate(steps, start=1):
            mine = [r for r in step_rows if r["step"] == str(number)]
            log.write(f"step{number}_{name}_removed\t{sum(int(r['removed']) for r in mine)}\n")
            log.write(f"step{number}_{name}_changed\t{sum(int(r['changed']) for r in mine)}\n")


if __name__ == "__main__":
    main()
