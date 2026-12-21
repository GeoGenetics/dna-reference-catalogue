"""STAGE 1 - metadata filters for NCBI Datasets assembly metadata (before download).

Each filter is used only if its setting is in the source's
`metadata_filters` (config.yaml), so every source picks its own. A setting
given as null is switched off, so that a build's own config file
(--configfile) can turn off a filter that config.yaml sets:
eukaryota re-implement the jq filter of the GeoGenetics v3 catalogue
(run.sh); bacteria and archaea use NCBI's CheckM estimates instead.
Filters run in a fixed order, and each assembly is reported with the FIRST
filter it failed.

  setting                   keeps an assembly if               missing value
  assembly_status           assembly_status equals it          fails
  assembly_levels           assembly level is in the list      fails
                            (e.g. [Complete Genome] for viruses)
  exclude_genome_notes      it has none of these genome notes  passes
  exclude_hybrids           organism name has no " x "         passes
  exclude_biosample_owners  BioSample owner not in the list    passes
  min_contig_n50            contig N50 >= value                passes
  min_genome_coverage       sequencing coverage >= value       passes
  max_number_of_contigs     number of contigs <= value         passes
  max_gap_ratio             total / ungapped length < value    fails
  min_checkm_completeness   CheckM completeness >= value (%)   fails
  max_checkm_contamination  CheckM contamination <= value (%)  fails

CheckM is NCBI's estimate of how complete a prokaryote genome is and how
contaminated (genes from other organisms); an assembly without a CheckM
estimate fails, since its quality is unknown.

Always last, for every source (with --taxdump):
  taxid_in_taxonomy         the assembly's taxID is in the build's taxonomy
                            snapshot (directly or as a merged taxID)
NCBI keeps adding taxIDs; an assembly can carry one that is newer than the
taxdump downloaded for this build. Such an assembly could not be classified
with the release's taxonomy, so it waits for the next release.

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
    """Return the configured filters, in order, as (name, test) pairs.

    Each test takes one assembly record and returns True to KEEP it.
    """

    def assembly_status(r):
        return r["assembly_info"].get("assembly_status") == cfg["assembly_status"]

    def assembly_levels(r):
        return r["assembly_info"].get("assembly_level") in cfg["assembly_levels"]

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

    def checkm_completeness(r):
        value = to_number((r.get("checkm_info") or {}).get("completeness"))
        return value is not None and value >= cfg["min_checkm_completeness"]

    def checkm_contamination(r):
        value = to_number((r.get("checkm_info") or {}).get("contamination"))
        return value is not None and value <= cfg["max_checkm_contamination"]

    # (setting in config.yaml, filter name in the reports, test)
    available = [
        ("assembly_status", "assembly_status", assembly_status),
        ("assembly_levels", "assembly_level", assembly_levels),
        ("exclude_genome_notes", "genome_notes", genome_notes),
        ("exclude_hybrids", "hybrid_species", hybrid_species),
        ("exclude_biosample_owners", "biosample_owner", biosample_owner),
        ("min_contig_n50", "contig_n50", contig_n50),
        ("min_genome_coverage", "genome_coverage", genome_coverage),
        ("max_number_of_contigs", "number_of_contigs", number_of_contigs),
        ("max_gap_ratio", "gap_ratio", gap_ratio),
        ("min_checkm_completeness", "checkm_completeness", checkm_completeness),
        ("max_checkm_contamination", "checkm_contamination", checkm_contamination),
    ]
    unknown = set(cfg) - {setting for setting, _, _ in available}
    if unknown:
        raise SystemExit(f"unknown metadata filter setting(s): {', '.join(sorted(unknown))}")
    return [(name, test) for setting, name, test in available
            if cfg.get(setting) is not None]


def taxonomy_filter(taxdump):
    """(name, test): keep assemblies whose taxID is in this taxonomy snapshot."""
    known = set()
    with open(f"{taxdump}/nodes.dmp") as handle:
        for line in handle:
            known.add(int(line.split("\t|\t", 1)[0]))
    with open(f"{taxdump}/merged.dmp") as handle:
        for line in handle:
            known.add(int(line.split("\t|\t", 1)[0]))

    def taxid_in_taxonomy(r):
        return int(r["organism"]["tax_id"]) in known

    return ("taxid_in_taxonomy", taxid_in_taxonomy)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--filters", required=True, help="filter settings as JSON")
    parser.add_argument("--taxdump", default="",
                        help="taxdump folder: drop assemblies whose taxID it lacks")
    parser.add_argument("--output", required=True)
    parser.add_argument("--log", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    filters = build_filters(json.loads(args.filters))
    if args.taxdump:
        filters.append(taxonomy_filter(args.taxdump))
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