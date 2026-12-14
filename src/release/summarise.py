"""Release summary: one table with the key numbers of every source.

Reads the reports each step already wrote (it computes nothing new), so the
numbers here are the same ones the pipeline used.

Output: TSV with columns  source, step, metric, value
"""

import argparse
import csv
from pathlib import Path


def two_columns(path):
    """Read a 2-column TSV with a header (metric/step, value) into a dict."""
    with open(path) as handle:
        next(handle)
        return dict(line.rstrip("\n").split("\t")[:2] for line in handle if line.strip())


def table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, help="catalogue/<version>")
    parser.add_argument("--sources", required=True, help="name:type,name:type,...")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    meta = Path(args.build) / "metadata"
    rows = []

    def add(source, step, metric, value):
        rows.append((source, step, metric, value))

    for item in args.sources.split(","):
        source, kind = item.split(":")

        if kind == "ncbi_genomes":
            add(source, "1 metadata", "snapshot_date", (meta / f"{source}.METADATA_DATE").read_text().strip())
            filters = two_columns(meta / f"{source}.metadata_filters.log.tsv")
            steps = list(filters.items())
            add(source, "2 metadata filters", "assemblies_in", steps[0][1])
            add(source, "2 metadata filters", "assemblies_passed", steps[-1][1])
            best = two_columns(meta / f"{source}.best_per_species.log.tsv")
            for key in ("species_before_filters", "species_lost_by_filters", "best_per_species",
                        "chosen_refseq", "chosen_genbank"):
                add(source, "3 best per species", key, best.get(key, ""))

        if kind == "blast_db":
            add(source, "1 metadata", "snapshot_date", (meta / f"{source}.METADATA_DATE").read_text().strip())
            steps = list(two_columns(meta / f"{source}.metadata_filters.log.tsv").items())
            add(source, "2 metadata filters", "sequences_in", steps[0][1])
            for name, value in steps[1:]:
                add(source, "2 metadata filters", f"after_{name}", value)

        if kind == "fasta_archive":
            add(source, "1 metadata", "snapshot_date", (meta / f"{source}.METADATA_DATE").read_text().strip())
            log = two_columns(meta / f"{source}.metadata_filters.log.tsv")
            add(source, "2 taxIDs", "sequences_in", log["input"])
            for name in ("has_taxid", "taxid_in_taxonomy", "subset"):
                if name in log:
                    add(source, "2 taxIDs", f"after_{name}", log[name])
            for name in ("genomes_in", "genomes_without_sequences_kept",
                         "genomes_with_several_taxids"):
                add(source, "2 taxIDs", name, log[name])

        add(source, "4 selection", "genomes_selected", len(table(meta / f"{source}.selected.tsv")))

        stage2 = two_columns(meta / f"{source}.sequence_filters.log.tsv")
        for key in ("genomes_passed", "genomes_failed", "sequences_raw", "bp_raw",
                    "sequences_final_passed", "bp_final_passed"):
            add(source, "5 sequence filters", key, stage2[key])

        shards = table(meta / f"{source}.shards.summary.tsv")
        add(source, "6 shards", "shards", len(shards))
        add(source, "6 shards", "largest_shard_fasta_bytes", max(int(s["fasta_bytes"]) for s in shards))
        add(source, "6 shards", "most_sequences_in_a_shard", max(int(s["sequences"]) for s in shards))
        add(source, "6 shards", "total_gz_bytes", sum(int(s["gz_bytes"]) for s in shards))

        seqs = two_columns(meta / f"{source}.sequences.log.tsv")
        for key, value in seqs.items():
            add(source, "7 sequences", key, value)

    with open(args.output, "w") as out:
        out.write("source\tstep\tmetric\tvalue\n")
        for row in rows:
            out.write("\t".join(map(str, row)) + "\n")


if __name__ == "__main__":
    main()
