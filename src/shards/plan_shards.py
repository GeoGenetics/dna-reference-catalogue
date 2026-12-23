"""Plan the shards of one source: which sequence goes into which shard.

All sequences of the source's PASS genomes (from stage 2) are put in a
random order with a fixed seed, then into shards one after another. A new
shard is started when the next sequence would break either limit:

  * uncompressed FASTA size   < --max-bytes
  * number of sequences       < --max-sequences

The random order: each sequence gets a key, a hash of the seed and its ID,
and the sequences are sorted by it ON DISK (GNU sort), so that any number
of sequences fits: the eukaryotes reached 625 million in a test build.
The same seed and IDs always give the same order.

The FASTA size of each sequence is known exactly from its length, because
shards are written by `samtools faidx` with a fixed line width:
    ">" + sequence_id + "\\n"   +   length   +   one "\\n" per line
A single sequence larger than the limit (not expected) gets a shard of
its own and is flagged.

Outputs
  --plan    TSV.gz: sequence_id, genome, length, fasta_bytes, shard,
            sorted by genome, then sequence_id (the order the later steps
            read it in)
  --shards  TSV: one row per shard with its planned totals
"""

import argparse
import csv
import gzip
import hashlib
import math
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from extsort import ExternalSort  # noqa: E402


def fasta_bytes(sequence_id, length, line_width):
    return len(sequence_id) + 2 + length + math.ceil(length / line_width)


def shuffle_key(seed, sequence_id):
    return hashlib.blake2b(f"{seed}:{sequence_id}".encode(), digest_size=8).hexdigest()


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
    parser.add_argument("--tmpdir", default="", help="for sorting (default: next to --plan)")
    args = parser.parse_args()
    tmpdir = args.tmpdir or f"{args.plan}.tmp"

    with open(args.genomes_report) as handle:
        genomes = sorted(r["genome"] for r in csv.DictReader(handle, delimiter="\t")
                         if r["status"] == "PASS")

    totals = {}
    partial = f"{args.plan}.partial"
    with ExternalSort(tmpdir, ["-t", "\t", "-k1,1", "-k2,2"]) as shuffled, \
            ExternalSort(tmpdir, ["-t", "\t", "-k1,1", "-k2,2"]) as by_genome:
        # 1. every sequence, under its random key
        for genome in genomes:
            with open(Path(args.genome_dir) / f"{genome}.fas.gz.fai") as handle:
                for line in handle:
                    seq_id, length = line.split("\t", 2)[:2]
                    size = fasta_bytes(seq_id, int(length), args.line_width)
                    shuffled.write(f"{shuffle_key(args.seed, seq_id)}\t{seq_id}\t"
                                   f"{genome}\t{length}\t{size}\n")

        # 2. in that order, fill shards one after another; both limits are
        # strict ("less than"). A sequence ID in two genomes has one key,
        # so its two lines are next to each other.
        shard, shard_bytes, shard_seqs = 1, 0, 0
        previous = (None, None)
        for line in shuffled.sorted():
            _, seq_id, genome, length, size = line.rstrip("\n").split("\t")
            if seq_id == previous[0]:
                raise SystemExit(f"sequence {seq_id} is in both {previous[1]} and {genome}")
            previous = (seq_id, genome)
            size = int(size)
            if shard_seqs > 0 and (shard_bytes + size >= args.max_bytes
                                   or shard_seqs + 1 >= args.max_sequences):
                shard, shard_bytes, shard_seqs = shard + 1, 0, 0
            shard_bytes += size
            shard_seqs += 1
            t = totals.setdefault(shard, {"sequences": 0, "bp": 0, "fasta_bytes": 0,
                                          "genomes": set()})
            t["sequences"] += 1
            t["bp"] += int(length)
            t["fasta_bytes"] += size
            t["genomes"].add(genome)
            by_genome.write(f"{genome}\t{seq_id}\t{length}\t{size}\t{shard}\n")

        # 3. the plan, by genome and sequence
        with gzip.open(partial, "wt", compresslevel=1) as out:
            out.write("sequence_id\tgenome\tlength\tfasta_bytes\tshard\n")
            for line in by_genome.sorted():
                genome, seq_id, rest = line.split("\t", 2)
                out.write(f"{seq_id}\t{genome}\t{rest}")
    os.replace(partial, args.plan)
    try:
        os.rmdir(tmpdir)
    except OSError:
        pass

    with open(args.shards, "w") as out:
        out.write("shard\tsequences\tbp\tfasta_bytes\tgenomes\toversized\n")
        for number, t in sorted(totals.items()):
            oversized = t["fasta_bytes"] >= args.max_bytes  # only a single huge sequence
            out.write(f"{number}\t{t['sequences']}\t{t['bp']}\t{t['fasta_bytes']}\t"
                      f"{len(t['genomes'])}\t{oversized}\n")


if __name__ == "__main__":
    main()
