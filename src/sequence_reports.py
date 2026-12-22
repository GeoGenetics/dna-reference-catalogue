"""Fetch NCBI sequence reports for one batch of genomes, in ONE request.

The genomes of the source (selected.tsv, sorted by accession) are split
into batches of --batch-size; this fetches batch number --batch.
NCBI's answer (one JSON line per sequence, each with its
"assembly_accession") is split into one file per genome:

    <outdir>/<accession>.jsonl.gz      same content as a single-genome report
    <outdir>/missing.txt               genomes NCBI returned nothing for

NCBI delivers the answer in pages of 1,000 sequences, and sometimes a
genome's answer simply stops after a full page (first full build: reports of
1,000, 4,000, 6,000 and 7,000 lines for genomes of 1,076 to 14,598 sequences,
one of them without its mitochondrion). A genome whose report has a multiple
of --page lines is therefore fetched again on its own, which returns every
sequence (a genome with exactly that many sequences is just fetched twice).

The batch request is tried --attempts times: NCBI's answer has broken off
mid-stream (twice in the first builds, without a message), and each failure
is now logged with the exit code, lines received and datasets' messages.

With --skip-over N, contig- and scaffold-level genomes with more than N
contigs (from the best-per-species table) get no report: NCBI pages its
answer by 1,000 sequences, and in the eukaryote test build without the N50
limit ~4,500 such genomes held 97% of all sequences, which took days to
fetch. Their sequences get molecule "unknown"; organelles are still found
by their FASTA headers. They are listed in skipped.txt.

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
import time
from pathlib import Path


def batch_accessions(selected, batch, size):
    with open(selected) as handle:
        accessions = sorted(r["accession"] for r in csv.DictReader(handle, delimiter="\t"))
    return accessions[(batch - 1) * size: batch * size]


def fetch_batch(command, partial, wanted):
    """One request for the whole batch, split into one file per genome.

    Returns the number of lines per genome. A failed or broken-off answer
    raises RuntimeError with what is known (exit code, lines received, the
    end of datasets' own messages), after removing what it had written.
    """
    for old in partial.glob("*.jsonl.gz"):
        old.unlink()
    handles, lines, received = {}, {}, 0
    stderr_path = partial / "datasets.stderr"
    try:
        with open(stderr_path, "w") as stderr, \
                subprocess.Popen(command, stdout=subprocess.PIPE, stderr=stderr,
                                 text=True) as proc:
            try:
                for line in proc.stdout:
                    if not line.strip():
                        continue
                    acc = json.loads(line).get("assembly_accession")
                    received += 1
                    if acc not in wanted:
                        continue  # never expected; ignore rather than mix genomes
                    if acc not in handles:
                        handles[acc] = gzip.open(partial / f"{acc}.jsonl.gz", "wt")
                    handles[acc].write(line)
                    lines[acc] = lines.get(acc, 0) + 1
            except (ValueError, OSError) as error:  # broken line, broken stream
                proc.kill()
                problem = f"{type(error).__name__}: {error}"
            else:
                problem = ""
        if proc.returncode != 0 and not problem:
            problem = f"datasets exit code {proc.returncode}"
    finally:
        for handle in handles.values():
            handle.close()
    if problem:
        tail = stderr_path.read_text().strip().splitlines()[-3:]
        for old in partial.glob("*.jsonl.gz"):
            old.unlink()
        raise RuntimeError(f"{problem} after {received} lines; datasets said: "
                           + (" | ".join(tail) or "nothing"))
    stderr_path.unlink()
    return lines


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected", required=True)
    parser.add_argument("--batch", type=int, required=True, help="1-based batch number")
    parser.add_argument("--batch-size", type=int, required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--page", type=int, default=1000,
                        help="NCBI's page size: a report of a multiple of it may be cut off")
    parser.add_argument("--attempts", type=int, default=3)
    parser.add_argument("--table", default="",
                        help="best-per-species table (assembly level, number of contigs)")
    parser.add_argument("--skip-over", type=int, default=0,
                        help="no report for contig/scaffold-level genomes with more contigs; 0: none")
    parser.add_argument("--wait", type=int, default=60,
                        help="seconds before the 2nd batch attempt (x2 before the 3rd ...)")
    args = parser.parse_args()

    accessions = batch_accessions(args.selected, args.batch, args.batch_size)
    if not accessions:
        sys.exit(f"batch {args.batch} is empty")

    outdir = Path(args.outdir)
    partial = outdir.with_name(outdir.name + ".partial")
    shutil.rmtree(partial, ignore_errors=True)
    partial.mkdir(parents=True)

    skipped = []
    if args.skip_over:
        if not args.table:
            sys.exit("--skip-over needs --table")
        batch = set(accessions)
        with open(args.table) as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                if (r["accession"] in batch and r["assembly_level"] in ("Contig", "Scaffold")
                        and int(r["number_of_contigs"] or 0) > args.skip_over):
                    skipped.append(r["accession"])
        skipped.sort()
        accessions = [a for a in accessions if a not in set(skipped)]
    (partial / "skipped.txt").write_text("".join(f"{a}\n" for a in skipped))

    list_file = partial / "accessions.txt"
    list_file.write_text("\n".join(accessions) + "\n")
    key = ["--api-key", os.environ["NCBI_API_KEY"]] if os.environ.get("NCBI_API_KEY") else []
    command = ["datasets", "summary", "genome", "accession", "--inputfile", str(list_file),
               "--report", "sequence", "--as-json-lines"] + key

    wanted = set(accessions)
    lines = {}
    for attempt in range(1, args.attempts + 1 if accessions else 1):
        try:
            lines = fetch_batch(command, partial, wanted)
            break
        except RuntimeError as error:
            print(f"batch request, attempt {attempt} of {args.attempts} failed: {error}",
                  flush=True)
            if attempt == args.attempts:
                sys.exit(f"batch {args.batch}: NCBI's answer failed {args.attempts} times")
            time.sleep(args.wait * attempt)

    # Reports that end on a page boundary may be cut off: fetch each genome
    # on its own, which is complete.
    capped = sorted(a for a, n in lines.items() if n % args.page == 0)
    for acc in capped:
        single = ["datasets", "summary", "genome", "accession", acc,
                  "--report", "sequence", "--as-json-lines"] + key
        for attempt in range(1, args.attempts + 1):
            result = subprocess.run(single, capture_output=True, text=True)
            if result.returncode == 0 and result.stdout.strip():
                break
            print(f"{acc}: single request, attempt {attempt} failed", flush=True)
            if attempt == args.attempts:
                sys.exit(f"{acc}: could not fetch its full sequence report")
            time.sleep(30 * attempt)
        rows = [l for l in result.stdout.splitlines() if l.strip()]
        with gzip.open(partial / f"{acc}.jsonl.gz", "wt") as handle:
            handle.writelines(l + "\n" for l in rows)
        print(f"{acc}: {lines[acc]} sequences in the batch answer, {len(rows)} on its own",
              flush=True)

    missing = sorted(wanted - set(lines))
    (partial / "missing.txt").write_text("".join(f"{a}\n" for a in missing))
    list_file.unlink()

    shutil.rmtree(outdir, ignore_errors=True)
    os.replace(partial, outdir)
    print(f"batch {args.batch}: {len(lines)} genomes with a report, {len(missing)} without, "
          f"{len(skipped)} skipped (too many contigs), "
          f"{len(capped)} fetched again on their own (report ended on a page boundary)")


if __name__ == "__main__":
    main()
