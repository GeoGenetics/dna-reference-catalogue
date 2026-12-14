"""Download one batch of selected genomes into the shared genome cache.

Genomes already in the cache (from this or any earlier build) are skipped:
an accession.version never changes at NCBI. The others are downloaded one
after another (src/download_genome.py), each tried up to --attempts times.

Writes --output (TSV: accession, status = cached | downloaded) only when
every genome of the batch is in the cache. If any genome still fails, the
script exits with an error after trying all the others, so a rerun only
has to fetch the missing ones.
"""

import argparse
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from batches import batch_slice, read_genomes  # noqa: E402
from download_genome import download  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected", required=True)
    parser.add_argument("--batch", type=int, required=True)
    parser.add_argument("--batch-size", type=int, required=True)
    parser.add_argument("--cache", required=True, help="folder of <accession>.fna.gz")
    parser.add_argument("--attempts", type=int, default=3)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    accessions = batch_slice(read_genomes(args.selected), args.batch, args.batch_size)
    if not accessions:
        sys.exit(f"batch {args.batch} is empty")
    cache = Path(args.cache)

    status, failed = {}, []
    for accession in accessions:
        path = cache / f"{accession}.fna.gz"
        if path.exists():
            status[accession] = "cached"
            continue
        for attempt in range(1, args.attempts + 1):
            start = time.time()
            try:
                download(accession, path)
                status[accession] = "downloaded"
                print(f"{accession}\tdownloaded\t{time.time() - start:.0f} s", flush=True)
                break
            except Exception as error:  # noqa: BLE001 - report and try again
                print(f"{accession}\tattempt {attempt} failed: {error}", flush=True)
                if attempt < args.attempts:
                    time.sleep(30 * attempt)
        else:
            failed.append(accession)

    cached = sum(1 for s in status.values() if s == "cached")
    print(f"batch {args.batch}: {len(accessions)} genomes, {cached} already cached, "
          f"{len(status) - cached} downloaded, {len(failed)} failed", flush=True)
    if failed:
        sys.exit("failed: " + " ".join(failed))

    partial = f"{args.output}.partial"
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(partial, "w") as out:
        out.write("accession\tstatus\n")
        for accession in accessions:
            out.write(f"{accession}\t{status[accession]}\n")
    os.replace(partial, args.output)


if __name__ == "__main__":
    main()
