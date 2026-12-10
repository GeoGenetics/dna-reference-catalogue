"""User-facing genome tables (src/annotation/genome_tables.py)."""

import csv
import gzip
import json
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "src" / "annotation" / "genome_tables.py"

# taxid: (parent, rank, name). "superkingdom" is NCBI's old name for "domain".
TREE = {
    1: (1, "no rank", "root"),
    2759: (1, "superkingdom", "Eukaryota"),
    33208: (2759, "kingdom", "Metazoa"),
    7711: (33208, "phylum", "Chordata"),
    40674: (7711, "class", "Mammalia"),
    9443: (40674, "order", "Primates"),
    9604: (9443, "family", "Hominidae"),
    9605: (9604, "genus", "Homo"),
    9606: (9605, "species", "Homo sapiens"),
    63221: (9606, "subspecies", "Homo sapiens neanderthalensis"),
    9596: (9604, "genus", "Pan"),
    9598: (9596, "species", "Pan troglodytes"),
    9592: (9604, "genus", "Gorilla"),
    9593: (9592, "species", "Gorilla gorilla"),
}


def write_tsv(path, header, rows):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(map(str, row)) + "\n")


def record(accession, taxid, name):
    return {
        "accession": accession,
        "source_database": "SOURCE_DATABASE_REFSEQ" if accession.startswith("GCF") else
                           "SOURCE_DATABASE_GENBANK",
        "organism": {"tax_id": taxid, "organism_name": name,
                     "infraspecific_names": {"isolate": "x1"}},
        "assembly_info": {"assembly_level": "Chromosome", "assembly_status": "current",
                          "biosample": {"accession": "SAMN1", "owner": {"name": "Lab"}}},
        "assembly_stats": {"contig_n50": 50000, "total_sequence_length": "1000"},
    }


def run(tmp_path):
    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()
    with open(taxdump / "nodes.dmp", "w") as nodes, open(taxdump / "names.dmp", "w") as names:
        for taxid, (parent, rank, name) in TREE.items():
            nodes.write(f"{taxid}\t|\t{parent}\t|\t{rank}\t|\n")
            names.write(f"{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n")
    (taxdump / "merged.dmp").write_text("99999\t|\t9606\t|\n")

    assemblies = [
        ("GCF_000000001.1", 9606, "Homo sapiens", "PASS"),           # in the catalogue
        ("GCA_000000002.1", 63221, "Homo sapiens neanderthalensis", "PASS"),  # not best
        ("GCA_000000003.1", 9598, "Pan troglodytes", "contig_n50"),  # removed by filter
        ("GCA_000000004.1", 99999, "Homo sapiens (merged taxid)", "PASS"),  # not best
        ("GCA_000000005.1", 9598, "Pan troglodytes", "PASS"),        # best, not in subset
        ("GCA_000000007.1", 9593, "Gorilla gorilla", "PASS"),        # failed stage 2
    ]
    with gzip.open(tmp_path / "raw.jsonl.gz", "wt") as out:
        for accession, taxid, name, _ in assemblies:
            out.write(json.dumps(record(accession, taxid, name)) + "\n")
    write_tsv(tmp_path / "report.tsv.gz", ["accession", "organism_name", "tax_id", "result"],
              [(a, n, t, r) for a, t, n, r in assemblies])
    write_tsv(tmp_path / "best.tsv", ["accession", "species_taxid"],
              [("GCF_000000001.1", 9606), ("GCA_000000005.1", 9598), ("GCA_000000007.1", 9593)])
    write_tsv(tmp_path / "selected.tsv", ["accession"],
              [("GCF_000000001.1",), ("GCA_000000007.1",)])
    write_tsv(tmp_path / "checks.tsv", ["genome", "status"],
              [("GCF_000000001.1", "PASS"), ("GCA_000000007.1", "FAIL:min_bp")])
    write_tsv(tmp_path / "sequences.tsv.gz", ["sequence_id", "genome", "shard", "length", "organelle"],
              [("NC_1.1", "GCF_000000001.1", 2, 700, ""),
               ("NC_2.1", "GCF_000000001.1", 10, 250, ""),
               ("NC_012920.1", "GCF_000000001.1", 2, 50, "mitochondrion")])

    result = subprocess.run(
        [sys.executable, str(SCRIPT),
         "--metadata", str(tmp_path / "raw.jsonl.gz"),
         "--filter-report", str(tmp_path / "report.tsv.gz"),
         "--best", str(tmp_path / "best.tsv"), "--selected", str(tmp_path / "selected.tsv"),
         "--genome-checks", str(tmp_path / "checks.tsv"),
         "--sequences", str(tmp_path / "sequences.tsv.gz"), "--taxdump", str(taxdump),
         "--assemblies", str(tmp_path / "assemblies.tsv.gz"),
         "--genomes", str(tmp_path / "genomes.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    with gzip.open(tmp_path / "assemblies.tsv.gz", "rt") as handle:
        all_rows = list(csv.DictReader(handle, delimiter="\t"))
    with open(tmp_path / "genomes.tsv") as handle:
        genome_rows = list(csv.DictReader(handle, delimiter="\t"))
    return all_rows, genome_rows


def test_status_and_representative(tmp_path):
    rows, _ = run(tmp_path)
    by_acc = {r["accession"]: r for r in rows}
    assert {a: (r["status"], r["status_detail"]) for a, r in by_acc.items()} == {
        "GCF_000000001.1": ("in_catalogue", ""),
        "GCA_000000002.1": ("not_best_for_species", ""),
        "GCA_000000003.1": ("removed_by_metadata_filter", "contig_n50"),
        "GCA_000000004.1": ("not_best_for_species", ""),
        "GCA_000000005.1": ("not_in_subset", ""),
        "GCA_000000007.1": ("removed_by_sequence_filters", "FAIL:min_bp"),
    }
    # The subspecies and the merged taxid are represented by the species' genome.
    assert by_acc["GCA_000000002.1"]["representative_accession"] == "GCF_000000001.1"
    assert by_acc["GCA_000000004.1"]["representative_accession"] == "GCF_000000001.1"
    assert by_acc["GCA_000000003.1"]["representative_accession"] == "GCA_000000005.1"


def test_lineage_and_ncbi_fields(tmp_path):
    rows, _ = run(tmp_path)
    neanderthal = next(r for r in rows if r["accession"] == "GCA_000000002.1")
    assert neanderthal["tax_id"] == "63221"
    assert neanderthal["species_taxid"] == "9606"
    assert neanderthal["species_name"] == "Homo sapiens"
    assert [neanderthal[k] for k in ("genus", "family", "order", "class", "phylum",
                                     "kingdom", "domain")] == [
        "Homo", "Hominidae", "Primates", "Mammalia", "Chordata", "Metazoa", "Eukaryota"]
    assert neanderthal["source_database"] == "GENBANK"
    assert neanderthal["infraspecific_name"] == "isolate=x1"
    assert neanderthal["biosample_owner"] == "Lab"
    assert neanderthal["contig_n50"] == "50000"


def test_genomes_table_is_the_catalogue(tmp_path):
    rows, genomes = run(tmp_path)
    assert list(genomes[0]) == list(rows[0])  # same columns
    assert [g["accession"] for g in genomes] == ["GCF_000000001.1"]
    g = genomes[0]
    assert (g["catalogue_sequences"], g["catalogue_bp"], g["catalogue_mitochondrion"],
            g["catalogue_plastid"], g["catalogue_shards"]) == ("3", "1000", "1", "0", "2,10")
    # Out-of-catalogue rows leave the catalogue columns empty.
    assert next(r for r in rows if r["accession"] == "GCA_000000005.1")["catalogue_bp"] == ""


def test_sorted_by_species_catalogue_first(tmp_path):
    rows, _ = run(tmp_path)
    assert [r["accession"] for r in rows] == [
        "GCA_000000007.1",                                       # Gorilla gorilla
        "GCF_000000001.1", "GCA_000000002.1", "GCA_000000004.1",  # Homo sapiens
        "GCA_000000005.1", "GCA_000000003.1",                    # Pan troglodytes
    ]
