"""STAGE 1 - metadata filters for NCBI Datasets assembly metadata (before download).

Re-implements the jq filter for Eukaryota WGS from the GeoGenetics v3
reference catalogue (run.sh). Filters are applied in a fixed order, and
each assembly is reported with the FIRST filter it failed.

Outputs
  --output   JSON-lines of assemblies that passed every filter
  --log      TSV: number of assemblies remaining after each filter
  --report   TSV: one row per assembly with the filter it failed (or PASS)
"""

import argparse
import gzip
import json


def to_number(value):
    """Turn NCBI values like 45110 or "56.9616" into a float; None if missing."""
    if value is None or value == "":
        return None
    return float(value)


def build_filters(cfg):
    """Return the filters, in order, as (name, test) pairs.

    Each test takes one assembly record and returns True to KEEP it.
    """

    def assembly_status(r):
        return r["assembly_info"].get("assembly_status") == cfg["assembly_status"]

    def genome_notes(r):
        notes = r["assembly_info"].get("genome_notes", [])
        return not any(note in cfg["exclude_genome_notes"] for note in notes)

    def hybrid_species(r):
        if not cfg["exclude_hybrids"]:
            return True
        return " x " not in r["organism"]["organism_name"]

    def biosample_owner(r):
        owner = r["assembly_info"].get("biosample", {}).get("owner", {}).get("name")
        return owner not in cfg["exclude_biosample_owners"]

    def contig_n50(r):
        n50 = to_number(r["assembly_stats"].get("contig_n50"))
        return n50 is None or n50 >= cfg["min_contig_n50"]

    def genome_coverage(r):
        coverage = to_number(r["assembly_stats"].get("genome_coverage"))
        return coverage is None or coverage >= cfg["min_genome_coverage"]

    def number_of_contigs(r):
        n = to_number(r["assembly_stats"].get("number_of_contigs"))
        return n is None or n <= cfg["max_number_of_contigs"]

    def gap_ratio(r):
        total = to_number(r["assembly_stats"].get("total_sequence_length"))
        ungapped = to_number(r["assembly_stats"].get("total_ungapped_length"))
        if not total or not ungapped:
            return False  # cannot judge the gaps -> exclude
        return total / ungapped < cfg["max_gap_ratio"]

    return [
        ("assembly_status", assembly_status),
        ("genome_notes", genome_notes),
        ("hybrid_species", hybrid_species),
        ("biosample_owner", biosample_owner),
        ("contig_n50", contig_n50),
        ("genome_coverage", genome_coverage),
        ("number_of_contigs", number_of_contigs),
        ("gap_ratio", gap_ratio),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--filters", required=True, help="filter settings as JSON")
    parser.add_argument("--output", required=True)
    parser.add_argument("--log", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    filters = build_filters(json.loads(args.filters))
    remaining = {name: 0 for name, _ in filters}
    total = 0

    with gzip.open(args.input, "rt") as src, \
            gzip.open(args.output, "wt") as passed, \
            gzip.open(args.report, "wt") as report:
        report.write("accession\torganism_name\ttax_id\tresult\n")

        for line in src:
            record = json.loads(line)
            total += 1
            result = "PASS"
            for name, test in filters:
                if not test(record):
                    result = name
                    break
                remaining[name] += 1

            if result == "PASS":
                passed.write(line)
            report.write(
                f"{record['accession']}\t{record['organism']['organism_name']}\t"
                f"{record['organism']['tax_id']}\t{result}\n"
            )

    with open(args.log, "w") as log:
        log.write("step\tassemblies_remaining\n")
        log.write(f"input\t{total}\n")
        for name, _ in filters:
            log.write(f"{name}\t{remaining[name]}\n")


if __name__ == "__main__":
    main()