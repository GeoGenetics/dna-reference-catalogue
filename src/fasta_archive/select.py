"""Give every sequence of a FASTA archive its taxID, and choose the genomes.

Stage 1 of sources of type "fasta_archive" (e.g. PhyloNorway), after
unpack.py. The archive's sequence index (genome, sequence_id, length) is
joined with the source's acc2taxid on the sequence ID. The join sorts both
files on disk (GNU sort), so hundreds of millions of sequences need little
memory. Then, per sequence, in this order:

  has_taxid          the acc2taxid has the sequence (accession.version, or
                     accession when the FASTA IDs carry no version)
  taxid_fixes        corrections of the source's own taxIDs (optional TSV:
                     old_taxid <tab> new_taxid, as phylo_norway.fix.tsv in v3)
  taxid_in_taxonomy  the taxID is in the build's taxonomy; a merged taxID is
                     replaced by the one it was merged into

A sequence that fails is removed from its genome in stage 2 (first filter
step, exclude_ids), so every removal is also in the stage-2 reports.

Outputs
  --passed      TSV.gz: accession, taxid, species_taxid, length, genome
  --excluded    folder: <genome>.txt, the IDs to remove (empty file if none)
  --selected    TSV: one row per genome with at least one sequence kept
  --taxid-changes  TSV: taxIDs changed (fix, merged) or dropped, with counts
  --log         TSV: sequences remaining after each step
"""

import argparse
import csv
import gzip
import os
import random
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from select_best import ancestor_at_rank, load_taxonomy  # noqa: E402

SELECTED_COLUMNS = ["accession", "organism_name", "tax_id", "species_taxid",
                    "sequences", "sequences_kept", "total_sequence_length"]
VERSIONED = re.compile(r"\.\d+$")


def key_column(index_path, acc_header):
    """accession.version if the FASTA IDs carry a version (.1), else accession."""
    with gzip.open(index_path, "rt") as handle:
        next(handle)
        ids = [line.split("\t")[1] for _, line in zip(range(1000), handle)]
    versioned = sum(1 for i in ids if VERSIONED.search(i))
    column = "accession.version" if versioned > len(ids) / 2 else "accession"
    if column not in acc_header:
        sys.exit(f"acc2taxid has no column {column!r} (columns: {acc_header})")
    return column


def sorted_join(index_path, acc_path, column, tmp, memory, threads):
    """Yield (sequence_id, genome, length, taxid or "") for every indexed sequence."""
    with gzip.open(acc_path, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    k, t = header.index(column) + 1, header.index("taxid") + 1
    env = dict(os.environ, LC_ALL="C")
    sort = f"sort -t $'\\t' -k1,1 -S {memory} --parallel={threads} -T '{tmp}'"
    subprocess.run(["bash", "-o", "pipefail", "-c",
                    f"zcat '{index_path}' | tail -n +2 | awk -F'\\t' -v OFS='\\t' "
                    f"'{{print $2,$1,$3}}' | {sort} > '{tmp}/index.sorted'"],
                   check=True, env=env)
    subprocess.run(["bash", "-o", "pipefail", "-c",
                    f"zcat '{acc_path}' | tail -n +2 | awk -F'\\t' -v OFS='\\t' "
                    f"'{{print ${k},${t}}}' | {sort} > '{tmp}/acc.sorted'"],
                   check=True, env=env)
    join = subprocess.Popen(
        ["join", "-t", "\t", "-a", "1", "-e", "", "-o", "1.1,1.2,1.3,2.2",
         f"{tmp}/index.sorted", f"{tmp}/acc.sorted"],
        stdout=subprocess.PIPE, text=True, env=env)
    for line in join.stdout:
        yield line.rstrip("\n").split("\t")
    if join.wait() != 0:
        sys.exit("join failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", required=True, help="from unpack.py")
    parser.add_argument("--acc2taxid", required=True)
    parser.add_argument("--taxid-fixes", default="")
    parser.add_argument("--taxdump", required=True)
    parser.add_argument("--subset-n", type=int, default=0, help="test builds: genomes to keep")
    parser.add_argument("--subset-seed", type=int, default=0)
    parser.add_argument("--sort-memory", default="20G")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--passed", required=True)
    parser.add_argument("--excluded", required=True)
    parser.add_argument("--selected", required=True)
    parser.add_argument("--taxid-changes", required=True)
    parser.add_argument("--log", required=True)
    args = parser.parse_args()

    nodes, merged, names = load_taxonomy(args.taxdump)
    fixes = {}
    if args.taxid_fixes:
        with open(args.taxid_fixes) as handle:
            for line in handle:
                if line.strip():
                    old, new = line.split()[:2]
                    fixes[old] = new

    with gzip.open(args.acc2taxid, "rt") as handle:
        acc_header = handle.readline().rstrip("\n").split("\t")
    column = key_column(args.index, acc_header)
    print(f"joining on acc2taxid column {column}", flush=True)

    counts = Counter()
    changes = Counter()          # (old, new, reason) -> sequences
    excluded = defaultdict(list)  # genome -> IDs to remove
    per_genome = defaultdict(Counter)  # genome -> taxid -> sequences kept
    genome_seqs, genome_bp = Counter(), Counter()
    species_cache = {}
    previous_id = None

    passed_partial = f"{args.passed}.partial"
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(args.passed))) as tmp, \
            gzip.open(passed_partial, "wt", compresslevel=1) as out:
        out.write("accession\ttaxid\tspecies_taxid\tlength\tgenome\n")
        for seq_id, genome, length, taxid in sorted_join(
                args.index, args.acc2taxid, column, tmp, args.sort_memory, args.threads):
            if seq_id == previous_id:
                sys.exit(f"{seq_id}: twice in the archive, or twice in the acc2taxid")
            previous_id = seq_id
            counts["input"] += 1
            genome_seqs[genome] += 1
            if not taxid:
                excluded[genome].append(seq_id)
                changes[("", "", "no_taxid")] += 1
                continue
            counts["has_taxid"] += 1
            if taxid in fixes:
                changes[(taxid, fixes[taxid], "fix")] += 1
                taxid = fixes[taxid]
            counts["taxid_fixes"] += 1
            number = int(taxid)
            if number in merged:
                changes[(taxid, str(merged[number]), "merged")] += 1
                number = merged[number]
            if number not in nodes:
                excluded[genome].append(seq_id)
                changes[(taxid, "", "not_in_taxonomy")] += 1
                continue
            counts["taxid_in_taxonomy"] += 1
            if number not in species_cache:
                species = ancestor_at_rank(number, "species", nodes, merged)
                species_cache[number] = "" if species is None else str(species)
            out.write(f"{seq_id}\t{number}\t{species_cache[number]}\t{length}\t{genome}\n")
            per_genome[genome][number] += 1
            genome_bp[genome] += int(length)

    genomes = sorted(per_genome)  # genomes with at least one sequence kept
    dropped = sorted(set(genome_seqs) - set(genomes))
    if args.subset_n > 0:  # test builds: a reproducible random sample of genomes
        genomes = sorted(random.Random(args.subset_seed).sample(
            genomes, min(args.subset_n, len(genomes))))
    chosen = set(genomes)

    excluded_dir = Path(args.excluded)
    excluded_dir.mkdir(parents=True, exist_ok=True)
    for genome in genomes:
        with open(excluded_dir / f"{genome}.txt", "w") as handle:
            handle.writelines(i + "\n" for i in excluded.get(genome, []))

    with open(args.selected, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(SELECTED_COLUMNS)
        for genome in genomes:
            # The genome's taxID: the one most of its sequences have.
            taxid = per_genome[genome].most_common(1)[0][0]
            writer.writerow([genome, names.get(taxid, ""), taxid, species_cache[taxid],
                             genome_seqs[genome], sum(per_genome[genome].values()),
                             genome_bp[genome]])

    with open(args.taxid_changes, "w") as handle:
        handle.write("old_taxid\tnew_taxid\treason\tsequences\n")
        for (old, new, reason), n in sorted(changes.items(), key=lambda x: -x[1]):
            handle.write(f"{old}\t{new}\t{reason}\t{n}\n")

    with open(args.log, "w") as log:
        log.write("step\tsequences_remaining\n")
        for name in ("input", "has_taxid", "taxid_fixes", "taxid_in_taxonomy"):
            log.write(f"{name}\t{counts[name]}\n")
        if args.subset_n > 0:
            log.write(f"subset\t{sum(sum(per_genome[g].values()) for g in chosen)}\n")
        log.write(f"genomes_in\t{len(genome_seqs)}\n")
        log.write(f"genomes_without_sequences_kept\t{len(dropped)}\n")
        log.write(f"genomes_selected\t{len(genomes)}\n")
        log.write(f"genomes_with_several_taxids\t"
                  f"{sum(1 for g in genomes if len(per_genome[g]) > 1)}\n")

    if args.subset_n > 0:  # only the chosen genomes' sequences
        with gzip.open(passed_partial, "rt") as src, \
                gzip.open(f"{passed_partial}.subset", "wt", compresslevel=1) as dst:
            dst.write(src.readline())
            for line in src:
                if line.rstrip("\n").rsplit("\t", 1)[1] in chosen:
                    dst.write(line)
        os.replace(f"{passed_partial}.subset", passed_partial)
    os.replace(passed_partial, args.passed)


if __name__ == "__main__":
    main()
