"""Report what one sequence filter step did to one genome.

Compares the sequence lengths before and after the step (two tables of
"sequence_id <tab> length", as written by `seqkit fx2tab -n -i -l`).

Outputs
  --affected  TSV: every sequence the step removed or changed
  --summary   TSV: one row with sequences and bases before and after
"""

import argparse


def read_lengths(path):
    lengths = {}
    with open(path) as handle:
        for line in handle:
            seq_id, length = line.rstrip("\n").split("\t")[:2]
            lengths[seq_id] = int(length)
    return lengths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--step", required=True)
    parser.add_argument("--filter", required=True)
    parser.add_argument("--before", required=True)
    parser.add_argument("--after", required=True)
    parser.add_argument("--affected", required=True)
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()

    before = read_lengths(args.before)
    after = read_lengths(args.after)

    removed = changed = 0
    with open(args.affected, "w") as out:
        out.write("genome\tstep\tfilter\tsequence_id\tlength_before\tlength_after\taction\n")
        for seq_id, length in before.items():
            if seq_id not in after:
                removed += 1
                out.write(f"{args.genome}\t{args.step}\t{args.filter}\t{seq_id}\t{length}\t0\tremoved\n")
            elif after[seq_id] != length:
                changed += 1
                out.write(f"{args.genome}\t{args.step}\t{args.filter}\t{seq_id}\t{length}\t{after[seq_id]}\tchanged\n")

    with open(args.summary, "w") as out:
        out.write("genome\tstep\tfilter\tsequences_before\tbp_before\t"
                  "sequences_after\tbp_after\tremoved\tchanged\n")
        out.write(f"{args.genome}\t{args.step}\t{args.filter}\t"
                  f"{len(before)}\t{sum(before.values())}\t"
                  f"{len(after)}\t{sum(after.values())}\t{removed}\t{changed}\n")


if __name__ == "__main__":
    main()
