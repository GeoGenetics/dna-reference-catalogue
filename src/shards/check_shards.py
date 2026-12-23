"""Check all shards of one source against the plan, and summarise them.

Fails (exit 1) unless:
  * every planned sequence is in exactly one shard, the one planned
  * no sequence appears in two shards, and no shard holds an unplanned one
  * every shard is below both limits

Works shard by shard, so that only one shard's IDs are in memory at a
time (a source can have hundreds of millions of sequences): one pass over
the plan writes each shard's planned IDs to a file of its own, then each
shard's index is compared with its file. The plan holds every sequence
once (plan_shards.py checks that), so a sequence found in a shard other
than its planned one shows up there as unplanned.
"""

import argparse
import csv
import gzip
import os
import shutil
import sys
from pathlib import Path


class Errors(list):
    """Keeps the first 100 errors and counts the rest (a broken shard can
    have millions)."""

    def __init__(self):
        super().__init__()
        self.total = 0

    def append(self, error):
        self.total += 1
        if len(self) < 100:
            super().append(error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True)
    parser.add_argument("--shards", required=True, help="planned shards (TSV)")
    parser.add_argument("--shard-dir", required=True)
    parser.add_argument("--source", required=True)
    parser.add_argument("--max-bytes", type=int, required=True)
    parser.add_argument("--max-sequences", type=int, required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--tmpdir", default="", help="default: next to --summary")
    args = parser.parse_args()

    with open(args.shards) as handle:
        shards = list(csv.DictReader(handle, delimiter="\t"))
    tmpdir = Path(args.tmpdir or f"{args.summary}.tmp")
    tmpdir.mkdir(parents=True, exist_ok=True)

    rows = []
    errors = Errors()
    planned_total = 0
    outs = {s["shard"]: open(tmpdir / f"{s['shard']}.ids", "w") for s in shards}
    try:
        with gzip.open(args.plan, "rt") as handle:
            header = next(handle).rstrip("\n").split("\t")
            i_id, i_shard = header.index("sequence_id"), header.index("shard")
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                planned_total += 1
                out = outs.get(fields[i_shard])
                if out is None:
                    errors.append(f"{fields[i_id]} planned in shard {fields[i_shard]}, "
                                  "which is not in the shard list")
                    continue
                out.write(fields[i_id] + "\n")
    finally:
        for out in outs.values():
            out.close()

    found_total = 0
    for s in shards:
        number = s["shard"]
        prefix = Path(args.shard_dir) / f"{args.source}.{number}.fas.gz"
        with open(tmpdir / f"{number}.ids") as handle:
            planned = {line.rstrip("\n") for line in handle}
        os.remove(tmpdir / f"{number}.ids")
        found = set()
        n_index = 0
        with open(f"{prefix}.fai") as handle:
            for line in handle:
                seq_id = line.split("\t", 1)[0]
                n_index += 1
                if seq_id in found:
                    errors.append(f"{seq_id} twice in shard {number}")
                elif seq_id not in planned:
                    errors.append(f"{seq_id} in shard {number}, not planned there")
                found.add(seq_id)
        missing = planned - found
        if missing:
            errors.append(f"shard {number}: {len(missing)} planned sequences missing, "
                          f"e.g. {sorted(missing)[:3]}")
        found_total += len(found & planned)
        with open(Path(args.shard_dir) / f"{args.source}.{number}.stats.tsv") as handle:
            stats = next(csv.DictReader(handle, delimiter="\t"))
        n_bytes, n_seq = int(stats["fasta_bytes"]), int(stats["sequences"])
        if n_seq != n_index:
            errors.append(f"shard {number}: index has {n_index} sequences, stats {n_seq}")
        if n_seq >= args.max_sequences or (n_bytes >= args.max_bytes and n_seq > 1):
            errors.append(f"shard {number} breaks a limit ({n_seq} seqs, {n_bytes} bytes)")
        rows.append([number, n_seq, s["bp"], n_bytes, stats["genomes"],
                     prefix.stat().st_size])
    shutil.rmtree(tmpdir, ignore_errors=True)

    with open(args.summary, "w") as out:
        out.write("shard\tsequences\tbp\tfasta_bytes\tgenomes\tgz_bytes\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")

    if errors:
        for e in errors[:20]:
            print("FAIL:", e, file=sys.stderr)
        sys.exit(f"{errors.total} problems")
    print(f"OK: {len(rows)} shards, {found_total} of {planned_total} planned sequences, "
          "all in their shard and within limits")


if __name__ == "__main__":
    main()
