"""Fetch NCBI sequence reports for one batch of genomes, in ONE request.

The genomes of the source (selected.tsv, sorted by accession) are split
into batches of --batch-size; this fetches batch number --batch.
NCBI's answer (one JSON line per sequence, each with its
"assembly_accession") is split into one file per genome:

    <outdir>/<accession>.jsonl.gz      same content as a single-genome report
    <outdir>/missing.txt               genomes NCBI returned nothing for

The folder is written under a temporary name and renamed when complete.
The NCBI API key is taken from NCBI_API_KEY, if set.
"""

import argparse
import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path


def batch_accessions(selected, batch, size):
    with open(selected) as handle:
        accessions = sorted(r["accession"] for r in csv.DictReader(handle, delimiter="\t"))
    return accessions[(batch - 1) * size: batch * size]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected", required=True)
    parser.add_argument("--batch", type=int, required=True, help="1-based batch number")
    parser.add_argument("--batch-size", type=int, required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    accessions = batch_accessions(args.selected, args.batch, args.batch_size)
    if not accessions:
        sys.exit(f"batch {args.batch} is empty")

    outdir = Path(args.outdir)
    partial = outdir.with_name(outdir.name + ".partial")
    shutil.rmtree(partial, ignore_errors=True)
    partial.mkdir(parents=True)

    list_file = partial / "accessions.txt"
    list_file.write_text("\n".join(accessions) + "\n")
    command = ["datasets", "summary", "genome", "accession", "--inputfile", str(list_file),
               "--report", "sequence", "--as-json-lines"]
    if os.environ.get("NCBI_API_KEY"):
        command += ["--api-key", os.environ["NCBI_API_KEY"]]

    wanted = set(accessions)
    handles = {}
    try:
        with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as proc:
            for line in proc.stdout:
                if not line.strip():
                    continue
                acc = json.loads(line).get("assembly_accession")
                if acc not in wanted:
                    continue  # never expected; ignore rather than mix genomes
                if acc not in handles:
                    handles[acc] = gzip.open(partial / f"{acc}.jsonl.gz", "wt")
                handles[acc].write(line)
        if proc.returncode != 0:
            sys.exit(f"datasets failed with exit code {proc.returncode}")
    finally:
        for handle in handles.values():
            handle.close()

    missing = sorted(wanted - set(handles))
    (partial / "missing.txt").write_text("".join(f"{a}\n" for a in missing))
    list_file.unlink()

    shutil.rmtree(outdir, ignore_errors=True)
    os.replace(partial, outdir)
    print(f"batch {args.batch}: {len(handles)} genomes with a report, {len(missing)} without")


if __name__ == "__main__":
    main()
