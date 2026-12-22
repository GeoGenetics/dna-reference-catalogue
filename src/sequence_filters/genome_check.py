"""Final stage-2 check of one genome: is enough left after the filters?

Reads the genome's final .fai index and the summary of its first filter
step (for the numbers before any filtering), and writes one row:
accession, sequences and bases before/after, the long-contig fraction (if
that check is configured), and PASS or the reason the whole genome is
rejected.

Optional (genome_check: long_contigs: in config.yaml), on the RAW genome:
the fraction of its bases in contigs of at least min_length bp
(src/sequence_filters/long_contigs.py) must be at least min_fraction.
A genome that fails is left out, and with it its species (no fallback to
another assembly). In the pipeline, stage 2 only measures (min_fraction 0)
and aggregate.py applies the threshold, so it can change cheaply.
"""

import argparse
import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from long_contigs import long_contig_fraction  # noqa: E402

LONG_CONTIG_KEYS = {"min_length", "min_fraction", "split_at_n"}


def check_long_contigs_settings(settings):
    """Settings of the long-contig check, with split_at_n defaulting to true."""
    unknown = set(settings) - LONG_CONTIG_KEYS
    missing = {"min_length", "min_fraction"} - set(settings)
    if unknown or missing:
        raise SystemExit(f"genome_check long_contigs: needs min_length and min_fraction "
                         f"(and optionally split_at_n); unknown {sorted(unknown)}, "
                         f"missing {sorted(missing)}")
    if not 0 <= float(settings["min_fraction"]) <= 1:
        raise SystemExit("genome_check long_contigs: min_fraction is a fraction (0 to 1)")
    return {"min_length": int(settings["min_length"]),
            "min_fraction": float(settings["min_fraction"]),
            "split_at_n": bool(settings.get("split_at_n", True))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--fai", required=True)
    parser.add_argument("--first-step-summary", required=True)
    parser.add_argument("--min-sequences", type=int, required=True)
    parser.add_argument("--min-bp", type=int, required=True)
    parser.add_argument("--raw", default="", help="raw FASTA (for the long-contig check)")
    parser.add_argument("--long-contigs", default="",
                        help="JSON settings of the long-contig check; empty: not checked")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.first_step_summary) as handle:
        first = next(csv.DictReader(handle, delimiter="\t"))

    n_seq = n_bp = 0
    with open(args.fai) as handle:
        for line in handle:
            n_seq += 1
            n_bp += int(line.split("\t")[1])

    long_cfg = json.loads(args.long_contigs) if args.long_contigs else {}
    fraction = None
    if long_cfg:
        long_cfg = check_long_contigs_settings(long_cfg)
        if not args.raw:
            raise SystemExit("--raw is needed for the long-contig check")
        fraction = long_contig_fraction(args.raw, long_cfg["min_length"],
                                        long_cfg["split_at_n"])

    if n_seq < args.min_sequences:
        status = "FAIL:min_sequences"
    elif n_bp < args.min_bp:
        status = "FAIL:min_bp"
    elif fraction is not None and fraction < long_cfg["min_fraction"]:
        status = "FAIL:long_contig_fraction"
    else:
        status = "PASS"

    shown = "" if fraction is None else f"{fraction:.4f}"
    with open(args.output, "w") as out:
        out.write("genome\tsequences_raw\tbp_raw\tsequences_final\tbp_final\t"
                  "long_contig_fraction\tstatus\n")
        out.write(f"{args.genome}\t{first['sequences_before']}\t{first['bp_before']}\t"
                  f"{n_seq}\t{n_bp}\t{shown}\t{status}\n")


if __name__ == "__main__":
    main()
