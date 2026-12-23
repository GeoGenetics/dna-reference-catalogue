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
import gzip
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from extsort import sorted_file  # noqa: E402


def compare(shards_sorted, a2t_sorted):
    """Distinct IDs in the shards, and how many are only in one of the two.

    Both files are sorted in byte order; the shard file has "ID<TAB>where"
    lines (an ID may repeat: that is a duplicate, counted once here).
    """
    n_ids = only_shards = only_a2t = 0
    with open(shards_sorted) as s, open(a2t_sorted) as a:
        def shard_ids():
            previous = None
            for line in s:
                seq_id = line.split("\t", 1)[0]
                if seq_id != previous:
                    yield seq_id
                previous = seq_id
        x = next(shard_ids_iter := shard_ids(), None)
        y = next(a, None)
        y = y.rstrip("\n") if y is not None else None
        while x is not None or y is not None:
            if y is None or (x is not None and x < y):
                only_shards += 1
                n_ids += 1
                x = next(shard_ids_iter, None)
            elif x is None or y < x:
                only_a2t += 1
                y = next(a, None)
                y = y.rstrip("\n") if y is not None else None
            else:
                n_ids += 1
                x = next(shard_ids_iter, None)
                y = next(a, None)
                y = y.rstrip("\n") if y is not None else None
    return n_ids, only_shards, only_a2t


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

    # Sequence IDs are compared on disk, sorted (a source can have hundreds
    # of millions): per source a sorted file of "ID<TAB>source:shard" from
    # the shard indexes and one of the acc2taxid's IDs.
    tmp = Path(f"{args.output}.tmp")
    tmp.mkdir(parents=True, exist_ok=True)
    shard_files = []
    for source in args.sources.split(","):
        shard_dir = data / source / "shards"
        bp = 0
        bad_shards = []
        raw = tmp / f"{source}.shards"
        with open(raw, "w") as ids:
            for fai in sorted(shard_dir.glob(f"{source}.*.fas.gz.fai")):
                shard = fai.name[len(source) + 1:].split(".")[0]
                where = f"{source}:{shard}"
                n_seq = n_bytes = 0
                with open(fai) as handle:
                    for line in handle:
                        seq_id, length = line.split("\t", 2)[:2]
                        length = int(length)
                        n_seq += 1
                        n_bytes += len(seq_id) + 2 + length + math.ceil(length / args.line_width)
                        bp += length
                        ids.write(f"{seq_id}\t{where}\n")
                if n_seq >= args.max_sequences or (n_bytes >= args.max_bytes and n_seq > 1):
                    bad_shards.append(f"{shard} ({n_seq} seqs, {n_bytes} bytes)")
        record("shard_limits", source, not bad_shards,
               "all shards within limits" if not bad_shards else "; ".join(bad_shards[:5]))
        shards_sorted = sorted_file(raw, tmp, ["-t", "\t", "-k1,1"])
        os.remove(raw)
        shard_files.append(shards_sorted)

        taxids = set()
        raw = tmp / f"{source}.acc2taxid"
        with gzip.open(build / "taxonomy" / "ncbi" / f"{source}.acc2taxid.gz", "rt") as handle, \
                open(raw, "w") as ids:
            next(handle)
            for line in handle:
                _, acc_version, taxid = line.rstrip("\n").split("\t")
                ids.write(acc_version + "\n")
                taxids.add(taxid)
        a2t_sorted = sorted_file(raw, tmp, ["-u"])
        os.remove(raw)

        n_ids, only_shards, only_a2t = compare(shards_sorted, a2t_sorted)
        os.remove(a2t_sorted)
        record("acc2taxid_match", source, not only_shards and not only_a2t,
               f"{n_ids} sequences" if not (only_shards or only_a2t) else
               f"{only_shards} in shards without taxID, {only_a2t} taxIDs without sequence")

        unknown = sorted(taxids - nodes)
        record("taxids_known", source, not unknown,
               f"{len(taxids)} taxIDs, all in taxonomy" if not unknown else
               f"{len(unknown)} not in taxonomy, e.g. {unknown[:5]}")

        with open(build / "metadata" / f"{source}.sequence_filters.log.tsv") as handle:
            stage2 = dict(line.rstrip("\n").split("\t")[:2] for line in handle)
        want_seq, want_bp = int(stage2["sequences_final_passed"]), int(stage2["bp_final_passed"])
        record("counts_agree", source, want_seq == n_ids and want_bp == bp,
               f"stage 2: {want_seq} seqs / {want_bp} bp; shards: {n_ids} seqs / {bp} bp")

    # unique_ids: all sources' sorted files merged; a duplicate is two lines
    # with the same ID next to each other.
    n_all, duplicates, n_duplicates = 0, [], 0
    previous = (None, None)
    merged = subprocess.Popen(["sort", "-m", "-t", "\t", "-k1,1", *map(str, shard_files)],
                              stdout=subprocess.PIPE, text=True,
                              env=dict(os.environ, LC_ALL="C"))
    for line in merged.stdout:
        seq_id, where = line.rstrip("\n").split("\t")
        if seq_id == previous[0]:
            n_duplicates += 1
            if len(duplicates) < 3:
                duplicates.append(f"{seq_id} ({previous[1]} and {where})")
        else:
            n_all += 1
        previous = (seq_id, where)
    if merged.wait() != 0:
        raise SystemExit("sort -m failed")
    shutil.rmtree(tmp, ignore_errors=True)
    record("unique_ids", "all", not n_duplicates,
           f"{n_all} sequence IDs, all unique" if not n_duplicates else
           f"{n_duplicates} duplicates, e.g. {duplicates}")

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
