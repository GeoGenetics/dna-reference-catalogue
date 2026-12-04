"""Final stage-2 check of one genome: is enough left after the filters?

Reads the genome's final .fai index and the summary of its first filter
step (for the numbers before any filtering), and writes one row:
accession, sequences and bases before/after, and PASS or the reason
the whole genome is rejected.
"""

import argparse
import csv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--fai", required=True)
    parser.add_argument("--first-step-summary", required=True)
    parser.add_argument("--min-sequences", type=int, required=True)
    parser.add_argument("--min-bp", type=int, required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.first_step_summary) as handle:
        first = next(csv.DictReader(handle, delimiter="\t"))

    n_seq = n_bp = 0
    with open(args.fai) as handle:
        for line in handle:
            n_seq += 1
            n_bp += int(line.split("\t")[1])

    if n_seq < args.min_sequences:
        status = "FAIL:min_sequences"
    elif n_bp < args.min_bp:
        status = "FAIL:min_bp"
    else:
        status = "PASS"

    with open(args.output, "w") as out:
        out.write("genome\tsequences_raw\tbp_raw\tsequences_final\tbp_final\tstatus\n")
        out.write(f"{args.genome}\t{first['sequences_before']}\t{first['bp_before']}\t"
                  f"{n_seq}\t{n_bp}\t{status}\n")


if __name__ == "__main__":
    main()
