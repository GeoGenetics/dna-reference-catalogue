"""Write one shard: pull its sequences out of the genomes, bgzip the result.

Reads the shard's rows from the plan, and for each genome runs
`samtools faidx <genome> -r <its sequences>` (random access via the
genome's .fai/.gzi index, so each genome is read only where needed).
Sequences are grouped by genome while writing, which is much faster;
WHICH shard a sequence is in was already decided at random by the plan.

While writing it counts the uncompressed bytes and sequences and stops
with an error if they differ from the plan or break a limit.
"""

import argparse
import gzip
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True)
    parser.add_argument("--shard", required=True)
    parser.add_argument("--genome-dir", required=True)
    parser.add_argument("--line-width", type=int, required=True)
    parser.add_argument("--max-bytes", type=int, required=True)
    parser.add_argument("--max-sequences", type=int, required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--output", required=True)
    parser.add_argument("--stats", required=True)
    args = parser.parse_args()

    by_genome = defaultdict(list)
    planned_bytes = planned_seqs = 0
    # The plan can hold hundreds of millions of rows: split lines directly.
    with gzip.open(args.plan, "rt") as handle:
        header = next(handle).rstrip("\n").split("\t")
        i_id, i_genome, i_bytes, i_shard = (header.index(c) for c in
                                            ("sequence_id", "genome", "fasta_bytes", "shard"))
        for line in handle:
            row = line.rstrip("\n").split("\t")
            if row[i_shard] == args.shard:
                by_genome[row[i_genome]].append(row[i_id])
                planned_bytes += int(row[i_bytes])
                planned_seqs += 1

    written_bytes = written_seqs = 0
    # Written under a temporary name and renamed only when complete and
    # checked: a stopped run never leaves a cut-off shard that looks finished.
    partial = f"{args.output}.partial"
    with open(partial, "wb") as out, tempfile.TemporaryDirectory() as tmp:
        bgzip = subprocess.Popen(["bgzip", "--threads", str(args.threads), "--compress-level", "1", "-c"],
                                 stdin=subprocess.PIPE, stdout=out)
        for genome in sorted(by_genome):
            regions = Path(tmp) / "regions.txt"
            regions.write_text("\n".join(by_genome[genome]) + "\n")
            faidx = subprocess.Popen(
                ["samtools", "faidx", str(Path(args.genome_dir) / f"{genome}.fas.gz"),
                 "-r", str(regions), "-n", str(args.line_width)],
                stdout=subprocess.PIPE)
            for chunk in iter(lambda: faidx.stdout.read(1 << 20), b""):
                written_bytes += len(chunk)
                written_seqs += chunk.count(b">")
                bgzip.stdin.write(chunk)
            if faidx.wait() != 0:
                sys.exit(f"samtools faidx failed for {genome}")
        bgzip.stdin.close()
        if bgzip.wait() != 0:
            sys.exit("bgzip failed")

    problems = []
    if written_bytes != planned_bytes:
        problems.append(f"wrote {written_bytes} bytes, plan says {planned_bytes}")
    if written_seqs != planned_seqs:
        problems.append(f"wrote {written_seqs} sequences, plan says {planned_seqs}")
    if written_bytes >= args.max_bytes and written_seqs > 1:
        problems.append(f"{written_bytes} bytes is not below the limit {args.max_bytes}")
    if written_seqs >= args.max_sequences:
        problems.append(f"{written_seqs} sequences is not below the limit {args.max_sequences}")
    if problems:
        os.remove(partial)
        sys.exit(f"shard {args.shard}: " + "; ".join(problems))
    os.replace(partial, args.output)

    with open(args.stats, "w") as out:
        out.write("shard\tsequences\tfasta_bytes\tgenomes\n")
        out.write(f"{args.shard}\t{written_seqs}\t{written_bytes}\t{len(by_genome)}\n")


if __name__ == "__main__":
    main()
