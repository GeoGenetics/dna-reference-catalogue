"""Release-wide validation. Every check must PASS for the release to count.

Checks, across all sources of the release:
  1. unique_ids        no sequence ID appears twice in the shards
  2. acc2taxid_match   per source: acc2taxid IDs == IDs in its shards
  3. taxids_known      every taxID exists in the release's taxonomy snapshot
  4. shard_limits      every shard below both limits (recomputed from its index)
  5. counts_agree      per source: sequences and bp after stage 2 == in shards

Output: TSV  check, source, status (PASS/FAIL), detail. Every check runs, and
the table is always written; failed checks are also printed. A build with any
FAIL cannot be published (publish.py refuses it). With --strict, the exit code
is 1 if any check failed.
"""

import argparse
import csv
import gzip
import math
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True)
    parser.add_argument("--data-dir", default="",
                        help="genomes and shards (default: <build>/data)")
    parser.add_argument("--sources", required=True, help="comma-separated source names")
    parser.add_argument("--taxdump", required=True)
    parser.add_argument("--max-bytes", type=int, required=True)
    parser.add_argument("--max-sequences", type=int, required=True)
    parser.add_argument("--line-width", type=int, required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--strict", action="store_true",
                        help="exit with code 1 if any check fails")
    args = parser.parse_args()

    build = Path(args.build)
    data = Path(args.data_dir) if args.data_dir else build / "data"
    results = []

    def record(check, source, ok, detail):
        results.append((check, source, "PASS" if ok else "FAIL", detail))

    nodes = set()
    with open(Path(args.taxdump) / "nodes.dmp") as handle:
        for line in handle:
            nodes.add(line.split("\t", 1)[0])

    seen = {}  # sequence ID -> source:shard
    duplicates = []
    for source in args.sources.split(","):
        shard_dir = data / source / "shards"
        ids, bp = set(), 0
        bad_shards = []
        for fai in sorted(shard_dir.glob(f"{source}.*.fas.gz.fai")):
            shard = fai.name[len(source) + 1:].split(".")[0]
            n_seq = n_bytes = 0
            with open(fai) as handle:
                for line in handle:
                    seq_id, length = line.split("\t")[:2]
                    length = int(length)
                    n_seq += 1
                    n_bytes += len(seq_id) + 2 + length + math.ceil(length / args.line_width)
                    bp += length
                    ids.add(seq_id)
                    where = f"{source}:{shard}"
                    if seq_id in seen:
                        duplicates.append(f"{seq_id} ({seen[seq_id]} and {where})")
                    seen[seq_id] = where
            if n_seq >= args.max_sequences or (n_bytes >= args.max_bytes and n_seq > 1):
                bad_shards.append(f"{shard} ({n_seq} seqs, {n_bytes} bytes)")
        record("shard_limits", source, not bad_shards,
               "all shards within limits" if not bad_shards else "; ".join(bad_shards[:5]))

        a2t_ids, taxids = set(), set()
        with gzip.open(build / "taxonomy" / "ncbi" / f"{source}.acc2taxid.gz", "rt") as handle:
            next(handle)
            for line in handle:
                _, acc_version, taxid = line.rstrip("\n").split("\t")
                a2t_ids.add(acc_version)
                taxids.add(taxid)
        only_shards, only_a2t = ids - a2t_ids, a2t_ids - ids
        record("acc2taxid_match", source, not only_shards and not only_a2t,
               f"{len(ids)} sequences" if not (only_shards or only_a2t) else
               f"{len(only_shards)} in shards without taxID, {len(only_a2t)} taxIDs without sequence")

        unknown = sorted(taxids - nodes)
        record("taxids_known", source, not unknown,
               f"{len(taxids)} taxIDs, all in taxonomy" if not unknown else
               f"{len(unknown)} not in taxonomy, e.g. {unknown[:5]}")

        with open(build / "metadata" / f"{source}.sequence_filters.log.tsv") as handle:
            stage2 = dict(line.rstrip("\n").split("\t")[:2] for line in handle)
        want_seq, want_bp = int(stage2["sequences_final_passed"]), int(stage2["bp_final_passed"])
        record("counts_agree", source, want_seq == len(ids) and want_bp == bp,
               f"stage 2: {want_seq} seqs / {want_bp} bp; shards: {len(ids)} seqs / {bp} bp")

    record("unique_ids", "all", not duplicates,
           f"{len(seen)} sequence IDs, all unique" if not duplicates else
           f"{len(duplicates)} duplicates, e.g. {duplicates[:3]}")

    with open(args.output, "w") as out:
        out.write("check\tsource\tstatus\tdetail\n")
        for row in results:
            out.write("\t".join(row) + "\n")

    failed = [r for r in results if r[2] == "FAIL"]
    for r in failed:
        print("FAIL:", *r, file=sys.stderr)
    sys.exit(1 if failed and args.strict else 0)


if __name__ == "__main__":
    main()
