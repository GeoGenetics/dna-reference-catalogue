"""Stage 2 for one batch of genomes: sequence filters, final genome, headers.

For every genome of the batch, the same steps (and the same commands) as
the former per-genome Snakemake rules:

  raw FASTA
    -> sequence_filters/<genome>/1.<filter>.fna.gz   (+ .summary.tsv, .affected.tsv)
    -> sequence_filters/<genome>/2.<filter>.fna.gz   ...
    -> genomes/<genome>.fas.gz (+ .fai, .gzi)       bgzipped and indexed
    -> genomes/<genome>.headers.tsv.gz               full FASTA headers
    -> genomes/<genome>.check.tsv                    PASS, or why it is rejected
                                                     (incl. the long-contig check)

The step FASTA files are deleted as soon as a genome is final; the reports
are kept. check.tsv is written last, so a genome whose check.tsv exists is
finished and is skipped when the batch is run again (e.g. after a stopped
run). Genomes run in parallel (--threads); if any genome fails, the others
still finish and the script exits with an error.

ADDING A NEW FILTER = one entry in FILTERS below: the seqkit (or other)
command that reads the step's input and writes its output. Its report of
removed or changed sequences is made for it.
"""

import argparse
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from batches import batch_slice, read_genomes  # noqa: E402


def exclude_ids(settings, genome):
    """Remove the sequences listed in <dir>/<genome>.txt (fasta_archive sources:
    no valid taxID). An empty list: copy unchanged."""
    path = Path(settings["dir"]) / f"{genome}.txt"
    if path.stat().st_size == 0:
        return ["seqkit", "seq"]
    return ["seqkit", "grep", "--invert-match", "--pattern-file", str(path)]


# filter name -> command (without input and output), from its config settings
FILTERS = {
    # Remove gap characters ('-', '.') from sequences (as in run.sh). Ns are kept.
    "remove_gaps": lambda settings, genome: ["seqkit", "seq", "--remove-gaps"],
    # Remove sequences shorter than `min_length` (run.sh: 1000 bp).
    "min_length": lambda settings, genome: ["seqkit", "seq", "--min-len", str(settings["min_length"])],
    "exclude_ids": exclude_ids,
}


def run(command, **kwargs):
    """Run a command (list) or a bash pipeline (str), failing on any error."""
    if isinstance(command, str):
        command = ["bash", "-o", "pipefail", "-c", command]
    subprocess.run(command, check=True, **kwargs)


def lengths_table(fasta, path):
    with open(path, "w") as out:
        run(["seqkit", "fx2tab", "-n", "-i", "-l", str(fasta)], stdout=out)


def make_headers(fasta, headers):
    """Full headers of the final genome: sequence ID <space> description."""
    partial = f"{headers}.partial"
    run(f"bgzip -dc '{fasta}' | {{ grep '^>' || true; }} | sed 's/^>//' | gzip > '{partial}'")
    os.replace(partial, headers)


def process(genome, args, filters):
    data = Path(args.data_dir)
    steps_dir = data / "sequence_filters" / genome
    final_dir = data / "genomes"
    fasta = final_dir / f"{genome}.fas.gz"
    fai, gzi = Path(f"{fasta}.fai"), Path(f"{fasta}.gzi")
    headers = final_dir / f"{genome}.headers.tsv.gz"
    check = final_dir / f"{genome}.check.tsv"

    if check.exists():  # finished earlier
        if not headers.exists():
            make_headers(fasta, headers)
        return "skipped"

    steps_dir.mkdir(parents=True, exist_ok=True)
    final_dir.mkdir(parents=True, exist_ok=True)
    previous = Path(args.raw_template.format(genome=genome))
    if not previous.exists():
        raise FileNotFoundError(f"{genome}: raw genome not found: {previous}")

    step_files = []
    for number, settings in enumerate(filters, start=1):
        name = settings["filter"]
        prefix = steps_dir / f"{number}.{name}"
        output = Path(f"{prefix}.fna.gz")
        # Written under a temporary name and renamed when complete.
        run(FILTERS[name](settings, genome) + [str(previous), "-o", f"{output}.partial.gz"])
        os.replace(f"{output}.partial.gz", output)
        step_files.append(output)

        summary = f"{prefix}.summary.tsv"
        lengths_table(previous, f"{summary}.before")
        lengths_table(output, f"{summary}.after")
        run([sys.executable, str(HERE / "compare_lengths.py"),
             "--genome", genome, "--step", str(number), "--filter", name,
             "--before", f"{summary}.before", "--after", f"{summary}.after",
             "--affected", f"{prefix}.affected.tsv", "--summary", summary])
        os.remove(f"{summary}.before")
        os.remove(f"{summary}.after")
        previous = output

    # Final genome: bgzip (level 1: 2x faster, ~9% larger) and index.
    run(f"seqkit seq --line-width {args.line_width} '{previous}' "
        f"| bgzip --compress-level 1 --threads 1 > '{fasta}.partial'")
    os.replace(f"{fasta}.partial", fasta)
    count = subprocess.run(f"seqkit fx2tab -n '{fasta}' | wc -l", shell=True, check=True,
                           capture_output=True, text=True).stdout.strip()
    if int(count) > 0:
        run(["samtools", "faidx", str(fasta)])
    else:
        # Nothing left: samtools cannot index an empty file. Empty index
        # files; genome_check marks the genome as FAIL.
        fai.write_text("")
        gzi.write_bytes(b"")
    make_headers(fasta, headers)

    first_summary = steps_dir / f"1.{filters[0]['filter']}.summary.tsv"
    run([sys.executable, str(HERE / "genome_check.py"),
         "--genome", genome, "--fai", str(fai),
         "--first-step-summary", str(first_summary),
         "--min-sequences", str(args.min_sequences), "--min-bp", str(args.min_bp),
         "--raw", args.raw_template.format(genome=genome),
         "--long-contigs", args.long_contigs,
         "--output", f"{check}.partial"])
    for path in step_files:
        path.unlink()
    os.replace(f"{check}.partial", check)  # last: the genome is finished
    return "done"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected", required=True)
    parser.add_argument("--batch", type=int, required=True)
    parser.add_argument("--batch-size", type=int, required=True)
    parser.add_argument("--raw-template", required=True,
                        help="path of a raw genome, with {genome}")
    parser.add_argument("--data-dir", required=True, help="work/<source>")
    parser.add_argument("--filters", required=True, help="JSON list of the filter steps")
    parser.add_argument("--min-sequences", type=int, required=True)
    parser.add_argument("--min-bp", type=int, required=True)
    parser.add_argument("--long-contigs", default="",
                        help="JSON settings of the long-contig check (genome_check.py); empty: none")
    parser.add_argument("--line-width", type=int, default=60)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    filters = json.loads(args.filters)
    if not filters:
        sys.exit("at least one sequence filter is needed (its report gives the raw counts)")
    unknown = sorted({f["filter"] for f in filters} - set(FILTERS))
    if unknown:
        sys.exit(f"unknown sequence filter(s): {', '.join(unknown)}; known: {', '.join(FILTERS)}")

    genomes = batch_slice(read_genomes(args.selected), args.batch, args.batch_size)
    if not genomes:
        sys.exit(f"batch {args.batch} is empty")

    results, failed = {}, []
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        futures = {genome: pool.submit(process, genome, args, filters) for genome in genomes}
        for genome, future in futures.items():
            try:
                results[genome] = future.result()
            except Exception as error:  # noqa: BLE001 - report, finish the others
                print(f"{genome}: FAILED: {error}", file=sys.stderr, flush=True)
                failed.append(genome)

    done = sum(1 for r in results.values() if r == "done")
    print(f"batch {args.batch}: {len(genomes)} genomes, {done} processed, "
          f"{len(results) - done} already finished, {len(failed)} failed", flush=True)
    if failed:
        sys.exit("failed: " + " ".join(failed))

    data = Path(args.data_dir)
    partial = f"{args.output}.partial"
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(partial, "w") as out:
        out.write("genome\tstatus\n")
        for genome in genomes:
            with open(data / "genomes" / f"{genome}.check.tsv") as handle:
                lines = handle.read().splitlines()
            out.write(f"{genome}\t{lines[1].split(chr(9))[-1]}\n")
    os.replace(partial, args.output)


if __name__ == "__main__":
    main()
