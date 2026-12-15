"""Assemble the raw FASTA of one chunk from its parts in all volumes.

The parts (<parts>/<volume>/<chunk>.fna.gz, from split_volume.py) are
concatenated (concatenated gzip files are one valid gzip file). Fails if the
number of sequences differs from the chunk's list: then a sequence selected
from the listing was not found when reading the volumes.
"""

import argparse
import csv
import os
import shutil
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chunk", required=True)
    parser.add_argument("--ids", required=True, help="<chunk>.txt from blast_db_select")
    parser.add_argument("--counts", nargs="+", required=True,
                        help="counts.tsv of every volume (from split_volume.py)")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.ids) as handle:
        expected = sum(1 for line in handle if line.strip())
    found, parts = 0, []
    for counts in sorted(args.counts):
        with open(counts) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row["chunk"] == args.chunk:
                    found += int(row["sequences"])
                    parts.append(Path(counts).parent / f"{args.chunk}.fna.gz")
    if found != expected:
        sys.exit(f"{args.chunk}: {expected} sequences selected, {found} found in the volumes")

    partial = f"{args.output}.partial"
    with open(partial, "wb") as out:
        for part in parts:
            with open(part, "rb") as handle:
                shutil.copyfileobj(handle, out, 1 << 24)
    os.replace(partial, args.output)
    print(f"{args.chunk}: {found} sequences from {len(parts)} volumes", flush=True)


if __name__ == "__main__":
    main()
