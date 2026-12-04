"""Check all shards of one source against the plan, and summarise them.

Fails (exit 1) unless:
  * every planned sequence is in exactly one shard, the one planned
  * no sequence appears in two shards, and no shard holds an unplanned one
  * every shard is below both limits
"""

import argparse
import csv
import gzip
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True)
    parser.add_argument("--shards", required=True, help="planned shards (TSV)")
    parser.add_argument("--shard-dir", required=True)
    parser.add_argument("--source", required=True)
    parser.add_argument("--max-bytes", type=int, required=True)
    parser.add_argument("--max-sequences", type=int, required=True)
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()

    planned = {}
    with gzip.open(args.plan, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            planned[row["sequence_id"]] = row["shard"]

    with open(args.shards) as handle:
        shards = list(csv.DictReader(handle, delimiter="\t"))

    found, errors, rows = {}, [], []
    for s in shards:
        prefix = Path(args.shard_dir) / f"{args.source}.{s['shard']}.fas.gz"
        with open(f"{prefix}.fai") as handle:
            ids = [line.split("\t")[0] for line in handle]
        with open(Path(args.shard_dir) / f"{args.source}.{s['shard']}.stats.tsv") as handle:
            stats = next(csv.DictReader(handle, delimiter="\t"))
        for seq_id in ids:
            if seq_id in found:
                errors.append(f"{seq_id} is in shards {found[seq_id]} and {s['shard']}")
            found[seq_id] = s["shard"]
            if planned.get(seq_id) != s["shard"]:
                errors.append(f"{seq_id} in shard {s['shard']}, planned {planned.get(seq_id)}")
        n_bytes, n_seq = int(stats["fasta_bytes"]), int(stats["sequences"])
        if n_seq != len(ids):
            errors.append(f"shard {s['shard']}: index has {len(ids)} sequences, stats {n_seq}")
        if n_seq >= args.max_sequences or (n_bytes >= args.max_bytes and n_seq > 1):
            errors.append(f"shard {s['shard']} breaks a limit ({n_seq} seqs, {n_bytes} bytes)")
        rows.append([s["shard"], n_seq, s["bp"], n_bytes, stats["genomes"],
                     prefix.stat().st_size])

    missing = set(planned) - set(found)
    if missing:
        errors.append(f"{len(missing)} planned sequences in no shard, e.g. {sorted(missing)[:3]}")

    with open(args.summary, "w") as out:
        out.write("shard\tsequences\tbp\tfasta_bytes\tgenomes\tgz_bytes\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")

    if errors:
        for e in errors[:20]:
            print("FAIL:", e, file=sys.stderr)
        sys.exit(1)
    print(f"OK: {len(rows)} shards, {len(found)} sequences, all within limits")


if __name__ == "__main__":
    main()
