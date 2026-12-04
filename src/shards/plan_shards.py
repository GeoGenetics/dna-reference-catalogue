"""Plan the shards of one source: which sequence goes into which shard.

All sequences of the source's PASS genomes (from stage 2) are shuffled
with a fixed seed, then put into shards one after another. A new shard
is started when the next sequence would break either limit:

  * uncompressed FASTA size   < --max-bytes
  * number of sequences       < --max-sequences

The FASTA size of each sequence is known exactly from its length, because
shards are written by `samtools faidx` with a fixed line width:
    ">" + sequence_id + "\\n"   +   length   +   one "\\n" per line
A single sequence larger than the limit (not expected) gets a shard of
its own and is flagged.

Outputs
  --plan    TSV.gz: sequence_id, genome, length, fasta_bytes, shard
  --shards  TSV: one row per shard with its planned totals
"""

import argparse
import csv
import gzip
import math
import random
from pathlib import Path


def fasta_bytes(sequence_id, length, line_width):
    return len(sequence_id) + 2 + length + math.ceil(length / line_width)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genomes-report", required=True, help="stage-2 genomes report (TSV)")
    parser.add_argument("--genome-dir", required=True, help="data/<source>/genomes")
    parser.add_argument("--max-bytes", type=int, required=True)
    parser.add_argument("--max-sequences", type=int, required=True)
    parser.add_argument("--line-width", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--plan", required=True)
    parser.add_argument("--shards", required=True)
    args = parser.parse_args()

    with open(args.genomes_report) as handle:
        genomes = sorted(r["genome"] for r in csv.DictReader(handle, delimiter="\t")
                         if r["status"] == "PASS")

    # Every sequence of every PASS genome, in a fixed order before shuffling.
    sequences, seen = [], {}
    for genome in genomes:
        with open(Path(args.genome_dir) / f"{genome}.fas.gz.fai") as handle:
            for line in handle:
                seq_id, length = line.split("\t")[:2]
                if seq_id in seen:
                    raise SystemExit(f"sequence {seq_id} is in both {seen[seq_id]} and {genome}")
                seen[seq_id] = genome
                length = int(length)
                sequences.append([seq_id, genome, length,
                                  fasta_bytes(seq_id, length, args.line_width)])

    random.Random(args.seed).shuffle(sequences)

    # Fill shards one after another; both limits are strict ("less than").
    shard, shard_bytes, shard_seqs = 1, 0, 0
    totals = {}
    for row in sequences:
        size = row[3]
        if shard_seqs > 0 and (shard_bytes + size >= args.max_bytes
                               or shard_seqs + 1 >= args.max_sequences):
            shard, shard_bytes, shard_seqs = shard + 1, 0, 0
        row.append(shard)
        shard_bytes += size
        shard_seqs += 1
        t = totals.setdefault(shard, {"sequences": 0, "bp": 0, "fasta_bytes": 0, "genomes": set()})
        t["sequences"] += 1
        t["bp"] += row[2]
        t["fasta_bytes"] += size
        t["genomes"].add(row[1])

    with gzip.open(args.plan, "wt") as out:
        out.write("sequence_id\tgenome\tlength\tfasta_bytes\tshard\n")
        for row in sequences:
            out.write("\t".join(map(str, row)) + "\n")

    with open(args.shards, "w") as out:
        out.write("shard\tsequences\tbp\tfasta_bytes\tgenomes\toversized\n")
        for number, t in sorted(totals.items()):
            oversized = t["fasta_bytes"] >= args.max_bytes  # only a single huge sequence
            out.write(f"{number}\t{t['sequences']}\t{t['bp']}\t{t['fasta_bytes']}\t"
                      f"{len(t['genomes'])}\t{oversized}\n")


if __name__ == "__main__":
    main()
