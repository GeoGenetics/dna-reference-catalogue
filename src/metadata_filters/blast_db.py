"""STAGE 1 for a BLAST-database source (e.g. core_nt), as in the v3 catalogue.

Reads the per-sequence metadata listed from the database (blastdbcmd) and
keeps the sequences to put in the catalogue. Filters, in v3's order:

  setting                 keeps a sequence if
  min_length              length >= value                         (v3: 20)
  collapse_identical      it is the first with its sequence hash and taxID
                          (identical sequences of one taxon kept once)
  exclude_pdb             its ID is not a PDB entry ("pdb|...")
  exclude_taxa_of         its taxID is not EXACTLY the taxID of a genome of
                          these sources in this build (v3: the WGS eukaryote
                          genomes), so the source adds taxa without a genome
  exclude_sequences_of    its accession is not a sequence of a genome of these
                          sources (GenBank or RefSeq accession, from their
                          sequence reports): a genome's organelle records are
                          often in core_nt too, under another taxID (e.g. the
                          subspecies), which exclude_taxa_of does not catch
then always:
  taxid_in_taxonomy       its taxID is in the build's taxonomy (or merged)

Selected sequences are grouped into chunks (pseudo-genomes of --chunk-size
sequences) that go through stage 2 like genomes.

Outputs
  --passed    TSV.gz: accession, taxid, species_taxid, length, chunk, title
  --log       TSV: sequences remaining after each filter
  --selected  TSV: one row per chunk (the "genomes" of this source)
  --chunks    folder: <chunk>.txt, the accessions of each chunk
"""

import argparse
import csv
import gzip
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from select_best import ancestor_at_rank, load_taxonomy  # noqa: E402

SELECTED_COLUMNS = ["accession", "organism_name", "tax_id", "species_taxid",
                    "total_sequence_length"]


def genome_taxids(paths, checks=()):
    """taxIDs of the genomes in other sources' selected.tsv tables.

    With checks (each source's stage-2 genome table, same order), only the
    genomes that passed stage 2 count: a genome rejected there (e.g. too
    little of it in long sequences) is not in the catalogue, so its taxon
    keeps its core_nt sequences.
    """
    if checks and len(checks) != len(paths):
        raise SystemExit("--exclude-checks must give one table per --exclude-selected")
    taxids = set()
    for i, path in enumerate(paths):
        passed = None
        if checks:
            with open(checks[i]) as handle:
                passed = {r["genome"] for r in csv.DictReader(handle, delimiter="\t")
                          if r["status"] == "PASS"}
        with open(path) as handle:
            taxids.update(r["tax_id"] for r in csv.DictReader(handle, delimiter="\t")
                          if passed is None or r["accession"] in passed)
    return taxids


def load_excluded_sequences(raw, paths):
    """Accessions in the lists that are also in this database.

    The lists hold every sequence of the genome sources: 655 million IDs
    in the eukaryote test build, far more than fit in memory. Only those
    that occur in the database matter, so its own accessions are read first
    and each list is streamed against them.
    """
    if not paths:
        return set()
    with gzip.open(raw, "rt") as handle:
        next(handle)
        ours = {line.split("\t", 1)[0] for line in handle}
    excluded = set()
    for path in paths:
        with gzip.open(path, "rt") as handle:
            for line in handle:
                accession = line.strip()
                if accession in ours:
                    excluded.add(accession)
    del ours
    print(f"exclude_sequences_of: {len(excluded)} of the listed accessions are in this "
          "database", flush=True)
    return excluded


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", required=True, help="metadata from blastdbcmd (TSV.gz)")
    parser.add_argument("--filters", required=True, help="filter settings as JSON")
    parser.add_argument("--exclude-selected", nargs="*", default=[],
                        help="selected.tsv of the sources in exclude_taxa_of")
    parser.add_argument("--exclude-checks", nargs="*", default=[],
                        help="their stage-2 genome tables: only PASS genomes count")
    parser.add_argument("--exclude-sequences", nargs="*", default=[],
                        help="sequence accession lists (TSV.gz, one per line) of the "
                             "sources in exclude_sequences_of")
    parser.add_argument("--taxdump", required=True)
    parser.add_argument("--source", required=True, help="source name (chunk prefix)")
    parser.add_argument("--chunk-size", type=int, required=True)
    parser.add_argument("--subset-n", type=int, default=0, help="0 = all sequences")
    parser.add_argument("--subset-seed", type=int, default=12345)
    parser.add_argument("--passed", required=True)
    parser.add_argument("--log", required=True)
    parser.add_argument("--selected", required=True)
    parser.add_argument("--chunks", required=True)
    args = parser.parse_args()

    cfg = json.loads(args.filters)
    known = {"min_length", "collapse_identical", "exclude_pdb", "exclude_taxa_of",
             "exclude_sequences_of"}
    if set(cfg) - known:
        raise SystemExit(f"unknown filter setting(s): {', '.join(sorted(set(cfg) - known))}")

    nodes, merged, _ = load_taxonomy(args.taxdump)
    excluded_taxa = genome_taxids(args.exclude_selected, args.exclude_checks)
    excluded_sequences = load_excluded_sequences(args.input, args.exclude_sequences)
    if cfg.get("exclude_sequences_of") and not args.exclude_sequences:
        raise SystemExit("exclude_sequences_of is set, but no accession lists were given")
    seen = set()
    counts = {"input": 0}
    order = (["min_length"] * ("min_length" in cfg)
             + ["collapse_identical"] * bool(cfg.get("collapse_identical"))
             + ["exclude_pdb"] * bool(cfg.get("exclude_pdb"))
             + ["exclude_taxa_of"] * ("exclude_taxa_of" in cfg)
             + ["exclude_sequences_of"] * ("exclude_sequences_of" in cfg)
             + ["taxid_in_taxonomy"])
    counts.update({name: 0 for name in order})
    species_cache = {}
    kept = []

    with gzip.open(args.input, "rt") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            counts["input"] += 1
            taxid = r["taxid"]
            for name in order:
                if name == "min_length":
                    ok = int(r["length"]) >= cfg["min_length"]
                elif name == "collapse_identical":
                    key = (r["seq_hash"], taxid)
                    ok = key not in seen
                    seen.add(key)
                elif name == "exclude_pdb":
                    ok = not r["seq_id"].startswith("pdb|")
                elif name == "exclude_taxa_of":
                    ok = taxid not in excluded_taxa
                elif name == "exclude_sequences_of":
                    ok = r["accession"] not in excluded_sequences
                else:  # taxid_in_taxonomy
                    ok = int(taxid) in nodes or int(taxid) in merged
                if not ok:
                    break
                counts[name] += 1
            else:
                # A merged taxID is replaced by the taxID it was merged into:
                # the release's taxonomy only knows the current one.
                taxid = str(merged.get(int(taxid), int(taxid)))
                if taxid not in species_cache:
                    species = ancestor_at_rank(int(taxid), "species", nodes, merged)
                    species_cache[taxid] = "" if species is None else str(species)
                kept.append((r["accession"], taxid, species_cache[taxid],
                             int(r["length"]), r["title"]))

    if args.subset_n > 0:  # test builds: a reproducible random sample
        kept.sort()
        kept = random.Random(args.subset_seed).sample(kept, min(args.subset_n, len(kept)))
    kept.sort()

    chunks_dir = Path(args.chunks)
    chunks_dir.mkdir(parents=True, exist_ok=True)
    chunk_rows = []
    with gzip.open(args.passed, "wt") as out:
        out.write("accession\ttaxid\tspecies_taxid\tlength\tchunk\ttitle\n")
        for start in range(0, len(kept), args.chunk_size):
            chunk = f"{args.source}_chunk{start // args.chunk_size + 1:04d}"
            members = kept[start:start + args.chunk_size]
            with open(chunks_dir / f"{chunk}.txt", "w") as ids:
                for acc, taxid, species, length, title in members:
                    ids.write(acc + "\n")
                    out.write(f"{acc}\t{taxid}\t{species}\t{length}\t{chunk}\t{title}\n")
            chunk_rows.append([chunk, f"{args.source} sequences", "", "",
                               sum(m[3] for m in members)])

    with open(args.selected, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(SELECTED_COLUMNS)
        writer.writerows(chunk_rows)

    with open(args.log, "w") as log:
        log.write("step\tsequences_remaining\n")
        log.write(f"input\t{counts['input']}\n")
        for name in order:
            log.write(f"{name}\t{counts[name]}\n")
        if args.subset_n > 0:
            log.write(f"subset\t{len(kept)}\n")


if __name__ == "__main__":
    main()
