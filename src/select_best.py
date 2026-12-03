"""Pick the best assembly per species from filtered NCBI metadata.

Every assembly is placed in its species using the NCBI taxonomy
(subspecies, varieties and strains roll up to their species).
Within each species the best assembly is chosen by, in order:

  1. NCBI's own pick: refseq_category == "reference genome"
  2. Assembly level: Complete Genome > Chromosome > Scaffold > Contig
  3. RefSeq (GCF_) over GenBank (GCA_), if --prefer-refseq
  4. Higher contig N50
  5. Higher scaffold N50
  6. More recent release date
  7. Alphabetically first accession (only to make ties reproducible)

NOTE: run.sh used an internal script (filter_ncbi_dataset.py
--select-best species) whose ranking we have not seen. This ranking is
our own and should be compared with it when possible.

Outputs
  --output        JSON-lines: the chosen assembly per species
  --table         TSV: compact table of the chosen assemblies
  --species-lost  TSV: species that had assemblies before filtering but
                  none after, with the filters that removed them
  --log           TSV: counts
"""

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict

LEVEL_SCORE = {"Complete Genome": 4, "Chromosome": 3, "Scaffold": 2, "Contig": 1}

TABLE_COLUMNS = [
    "accession", "source_database", "organism_name", "tax_id",
    "species_taxid", "species_name", "assembly_level", "refseq_category",
    "contig_n50", "scaffold_n50", "number_of_contigs",
    "total_sequence_length", "release_date",
]


# ---------------------------------------------------------------- taxonomy

def load_taxonomy(taxdump):
    """Read nodes.dmp, merged.dmp and the scientific names from names.dmp."""
    nodes = {}  # taxid -> (parent taxid, rank)
    with open(f"{taxdump}/nodes.dmp") as handle:
        for line in handle:
            fields = line.rstrip("\t|\n").split("\t|\t")
            nodes[int(fields[0])] = (int(fields[1]), fields[2])

    merged = {}  # old taxid -> new taxid
    with open(f"{taxdump}/merged.dmp") as handle:
        for line in handle:
            old, new = line.rstrip("\t|\n").split("\t|\t")
            merged[int(old)] = int(new)

    names = {}  # taxid -> scientific name
    with open(f"{taxdump}/names.dmp") as handle:
        for line in handle:
            fields = line.rstrip("\t|\n").split("\t|\t")
            if fields[3] == "scientific name":
                names[int(fields[0])] = fields[1]

    return nodes, merged, names


def ancestor_at_rank(taxid, rank, nodes, merged):
    """Walk up the tree from taxid to the given rank. None if not found."""
    taxid = merged.get(int(taxid), int(taxid))
    while taxid in nodes:
        parent, node_rank = nodes[taxid]
        if node_rank == rank:
            return taxid
        if parent == taxid:  # reached the root
            return None
        taxid = parent
    return None


# ---------------------------------------------------------------- ranking

def to_number(value):
    if value is None or value == "":
        return 0.0
    return float(value)


def rank_key(record, prefer_refseq):
    """A tuple that sorts better assemblies higher."""
    info = record["assembly_info"]
    stats = record["assembly_stats"]
    return (
        info.get("refseq_category") == "reference genome",
        LEVEL_SCORE.get(info.get("assembly_level"), 0),
        prefer_refseq and record["accession"].startswith("GCF_"),
        to_number(stats.get("contig_n50")),
        to_number(stats.get("scaffold_n50")),
        info.get("release_date", ""),
    )


def is_better(new, old, prefer_refseq):
    new_key, old_key = rank_key(new, prefer_refseq), rank_key(old, prefer_refseq)
    if new_key != old_key:
        return new_key > old_key
    return new["accession"] < old["accession"]


# ---------------------------------------------------------------- main

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="filtered metadata (JSON-lines)")
    parser.add_argument("--filter-report", required=True, help="filter report of ALL assemblies")
    parser.add_argument("--taxdump", required=True)
    parser.add_argument("--rank", default="species")
    parser.add_argument("--prefer-refseq", action="store_true")
    parser.add_argument("--output", required=True)
    parser.add_argument("--table", required=True)
    parser.add_argument("--species-lost", required=True)
    parser.add_argument("--log", required=True)
    args = parser.parse_args()

    nodes, merged, names = load_taxonomy(args.taxdump)

    # 1. Best assembly per species among the assemblies that passed the filters.
    best = {}
    no_rank = Counter()
    n_input = 0
    with gzip.open(args.input, "rt") as handle:
        for line in handle:
            record = json.loads(line)
            n_input += 1
            taxid = record["organism"]["tax_id"]
            group = ancestor_at_rank(taxid, args.rank, nodes, merged)
            if group is None:
                no_rank[taxid] += 1
                group = taxid  # keep it, grouped on its own taxid
            if group not in best or is_better(record, best[group], args.prefer_refseq):
                best[group] = record

    chosen = sorted(best.items(), key=lambda item: item[1]["accession"])

    with gzip.open(args.output, "wt") as out:
        for _, record in chosen:
            out.write(json.dumps(record) + "\n")

    with open(args.table, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(TABLE_COLUMNS)
        for group, record in chosen:
            info, stats = record["assembly_info"], record["assembly_stats"]
            writer.writerow([
                record["accession"], record["source_database"],
                record["organism"]["organism_name"], record["organism"]["tax_id"],
                group, names.get(group, ""),
                info.get("assembly_level", ""), info.get("refseq_category", ""),
                stats.get("contig_n50", ""), stats.get("scaffold_n50", ""),
                stats.get("number_of_contigs", ""),
                stats.get("total_sequence_length", ""), info.get("release_date", ""),
            ])

    # 2. Species that had assemblies before filtering, but none after.
    reasons = defaultdict(Counter)  # species -> Counter of filter results
    with gzip.open(args.filter_report, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            taxid = int(row["tax_id"])
            group = ancestor_at_rank(taxid, args.rank, nodes, merged) or taxid
            reasons[group][row["result"]] += 1

    lost = [
        (group, counts) for group, counts in reasons.items()
        if counts["PASS"] == 0
    ]
    lost.sort(key=lambda item: -sum(item[1].values()))
    with open(args.species_lost, "w") as handle:
        handle.write(f"{args.rank}_taxid\t{args.rank}_name\tn_assemblies\tremoved_by\n")
        for group, counts in lost:
            removed_by = ",".join(f"{name}:{n}" for name, n in counts.most_common())
            handle.write(f"{group}\t{names.get(group, '')}\t{sum(counts.values())}\t{removed_by}\n")

    # 3. Counts.
    n_refseq = sum(r["accession"].startswith("GCF_") for _, r in chosen)
    with open(args.log, "w") as log:
        log.write("step\tcount\n")
        log.write(f"assemblies_after_filters\t{n_input}\n")
        log.write(f"{args.rank}_before_filters\t{len(reasons)}\n")
        log.write(f"{args.rank}_lost_by_filters\t{len(lost)}\n")
        log.write(f"best_per_{args.rank}\t{len(chosen)}\n")
        log.write(f"chosen_refseq\t{n_refseq}\n")
        log.write(f"chosen_genbank\t{len(chosen) - n_refseq}\n")
        log.write(f"assemblies_without_{args.rank}_ancestor\t{sum(no_rank.values())}\n")


if __name__ == "__main__":
    main()