"""User-facing genome tables of one NCBI source: find a genome, its taxID,
its place in the tree of life, and why it is (or is not) in the catalogue.

Both tables have the same columns, one row per assembly, sorted by species:

  --assemblies  TSV.gz: EVERY assembly NCBI returned for the source
  --genomes     TSV:    only the genomes in the catalogue (status in_catalogue)

The status column tells what happened to each assembly:

  in_catalogue                 in the shards
  not_best_for_species         passed the metadata filters, but another
                               assembly represents its species (see
                               representative_accession)
  not_in_subset                best for its species, but left out of a
                               test build (subset)
  removed_by_metadata_filter   status_detail = the first filter it failed
  removed_by_sequence_filters  status_detail = the stage-2 check it failed

The NCBI columns cover everything v3 reported in
wgs_eukaryota.metadata_filter.tsv; the lineage comes from the build's taxdump.
"""

import argparse
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from select_best import ancestor_at_rank, load_taxonomy  # noqa: E402

LINEAGE_RANKS = ["genus", "family", "order", "class", "phylum", "kingdom", "domain"]

STATS = [
    "total_sequence_length", "total_ungapped_length", "number_of_contigs",
    "contig_n50", "contig_l50", "number_of_scaffolds", "scaffold_n50",
    "scaffold_l50", "gaps_between_scaffolds_count",
    "number_of_component_sequences", "number_of_organelles", "gc_count",
    "gc_percent", "genome_coverage",
]

COLUMNS = (
    ["accession", "status", "status_detail", "representative_accession",
     "organism_name", "common_name", "infraspecific_name", "tax_id",
     "species_taxid", "species_name"]
    + LINEAGE_RANKS
    + ["catalogue_sequences", "catalogue_bp", "catalogue_mitochondrion",
       "catalogue_plastid", "catalogue_shards",
       "source_database", "paired_accession", "assembly_name", "assembly_level",
       "assembly_status", "assembly_type", "refseq_category", "release_date",
       "submitter", "bioproject_accession", "biosample_accession",
       "biosample_owner", "biosample_last_updated", "biosample_organism_name",
       "wgs_project_accession"]
    + STATS
)

STATUS_ORDER = {"in_catalogue": 0, "removed_by_sequence_filters": 1, "not_in_subset": 2,
                "not_best_for_species": 3, "removed_by_metadata_filter": 4}


def read_tsv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def clean(value):
    """One TSV cell: no tabs or line breaks, None -> empty."""
    if value is None:
        return ""
    return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def lineage(taxid, nodes, merged, names, cache):
    """species taxid + names of the species and of the higher ranks."""
    taxid = merged.get(int(taxid), int(taxid))
    if taxid in cache:
        return cache[taxid]
    found = {}
    node = taxid
    while node in nodes:
        parent, rank = nodes[node]
        if rank in ("superkingdom", "acellular root"):
            rank = "domain"  # NCBI 2025: "domain" for cells, "acellular root" for Viruses
        if rank not in found:
            found[rank] = node
        if parent == node:
            break
        node = parent
    species = found.get("species")
    result = {"species_taxid": species or "",
              "species_name": names.get(species, "") if species else ""}
    for rank in LINEAGE_RANKS:
        result[rank] = names.get(found[rank], "") if rank in found else ""
    cache[taxid] = result
    return result


def infraspecific(organism):
    """e.g. "strain=AX4; isolate=x" from organism.infraspecific_names."""
    names = organism.get("infraspecific_names") or {}
    return "; ".join(f"{key}={value}" for key, value in sorted(names.items()))


def catalogue_stats(path):
    """Per genome: sequences, bp, organelle counts and shards in the catalogue."""
    stats = defaultdict(lambda: {"catalogue_sequences": 0, "catalogue_bp": 0,
                                 "catalogue_mitochondrion": 0, "catalogue_plastid": 0,
                                 "shards": set()})
    with gzip.open(path, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            s = stats[row["genome"]]
            s["catalogue_sequences"] += 1
            s["catalogue_bp"] += int(row["length"])
            if row["organelle"] == "mitochondrion":
                s["catalogue_mitochondrion"] += 1
            elif row["organelle"] == "plastid":
                s["catalogue_plastid"] += 1
            s["shards"].add(row["shard"])
    for s in stats.values():
        s["catalogue_shards"] = ",".join(sorted(s.pop("shards"), key=int))
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--metadata", required=True, help="raw NCBI metadata (JSON-lines.gz)")
    parser.add_argument("--filter-report", required=True, help="metadata filter result per assembly")
    parser.add_argument("--best", required=True, help="best-per-species table")
    parser.add_argument("--selected", required=True, help="genomes of this build")
    parser.add_argument("--genome-checks", required=True, help="stage-2 result per genome")
    parser.add_argument("--sequences", required=True, help="per-sequence table (TSV.gz)")
    parser.add_argument("--taxdump", required=True)
    parser.add_argument("--rank", default="species", help="rank used by select_best")
    parser.add_argument("--assemblies", required=True)
    parser.add_argument("--genomes", required=True)
    args = parser.parse_args()

    nodes, merged, names = load_taxonomy(args.taxdump)
    filter_result = {r["accession"]: r["result"] for r in read_tsv(args.filter_report)}
    best = {r["accession"]: r for r in read_tsv(args.best)}
    representative = {r["species_taxid"]: r["accession"] for r in best.values()}
    selected = {r["accession"] for r in read_tsv(args.selected)}
    checks = {r["genome"]: r["status"] for r in read_tsv(args.genome_checks)}
    in_catalogue = catalogue_stats(args.sequences)

    rows, cache = [], {}
    with gzip.open(args.metadata, "rt") as handle:
        for line in handle:
            record = json.loads(line)
            accession = record["accession"]
            organism = record.get("organism", {})
            info = record.get("assembly_info", {})
            biosample = info.get("biosample", {})
            stats = record.get("assembly_stats", {})

            # Same species grouping as select_best (falls back to the taxid itself).
            group = ancestor_at_rank(organism["tax_id"], args.rank, nodes, merged)
            group = str(group if group is not None else organism["tax_id"])

            result = filter_result.get(accession, "")
            detail = ""
            if result != "PASS":
                status, detail = "removed_by_metadata_filter", result
            elif accession not in best:
                status = "not_best_for_species"
            elif accession not in selected:
                status = "not_in_subset"
            elif checks.get(accession) != "PASS":
                status = "removed_by_sequence_filters"
                detail = checks.get(accession, "not checked")
            else:
                status = "in_catalogue"

            row = {
                "accession": accession,
                "status": status,
                "status_detail": detail,
                "representative_accession": representative.get(group, ""),
                "organism_name": organism.get("organism_name"),
                "common_name": organism.get("common_name"),
                "infraspecific_name": infraspecific(organism),
                "tax_id": organism.get("tax_id"),
                "source_database": record.get("source_database", "").replace("SOURCE_DATABASE_", ""),
                "paired_accession": record.get("paired_accession"),
                "assembly_name": info.get("assembly_name"),
                "assembly_level": info.get("assembly_level"),
                "assembly_status": info.get("assembly_status"),
                "assembly_type": info.get("assembly_type"),
                "refseq_category": info.get("refseq_category"),
                "release_date": info.get("release_date"),
                "submitter": info.get("submitter"),
                "bioproject_accession": info.get("bioproject_accession"),
                "biosample_accession": biosample.get("accession"),
                "biosample_owner": (biosample.get("owner") or {}).get("name"),
                "biosample_last_updated": biosample.get("last_updated"),
                "biosample_organism_name": ((biosample.get("description") or {})
                                            .get("organism") or {}).get("organism_name"),
                "wgs_project_accession": (record.get("wgs_info") or {}).get("wgs_project_accession"),
            }
            row.update(lineage(organism["tax_id"], nodes, merged, names, cache))
            row.update({name: stats.get(name) for name in STATS})
            if status == "in_catalogue":
                row.update(in_catalogue.get(accession, {}))
            rows.append(row)

    rows.sort(key=lambda r: (r["species_name"] or r["organism_name"] or "",
                             STATUS_ORDER[r["status"]], r["accession"]))

    def write(handle, wanted):
        handle.write("\t".join(COLUMNS) + "\n")
        for row in wanted:
            handle.write("\t".join(clean(row.get(c)) for c in COLUMNS) + "\n")

    with gzip.open(args.assemblies, "wt") as out:
        write(out, rows)
    with open(args.genomes, "w") as out:
        write(out, [r for r in rows if r["status"] == "in_catalogue"])


if __name__ == "__main__":
    main()
