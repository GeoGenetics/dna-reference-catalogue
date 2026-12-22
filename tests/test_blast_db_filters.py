"""Stage 1 of BLAST-database sources such as core_nt (src/metadata_filters/blast_db.py)."""

import csv
import gzip
import json
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "src" / "metadata_filters" / "blast_db.py"
HEADER = ["accession", "seq_id", "title", "length", "seq_hash", "taxid",
          "common_name", "sci_name", "blast_name", "superkingdom"]

# root -> Eukaryota -> genus 10 -> species 11 (subspecies 12), species 13
TREE = {1: 1, 2759: 1, 10: 2759, 11: 10, 12: 11, 13: 10}
RANKS = {1: "no rank", 2759: "superkingdom", 10: "genus", 11: "species",
         12: "subspecies", 13: "species"}


def run(tmp_path, rows, filters, wgs_taxids=(), subset=0, chunk_size=2, wgs_sequences=(),
        wgs_failed=()):
    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()
    (taxdump / "nodes.dmp").write_text(
        "".join(f"{t}\t|\t{p}\t|\t{RANKS[t]}\t|\n" for t, p in TREE.items()))
    (taxdump / "names.dmp").write_text(
        "".join(f"{t}\t|\tname{t}\t|\t\t|\tscientific name\t|\n" for t in TREE))
    (taxdump / "merged.dmp").write_text("99\t|\t13\t|\n")
    raw = tmp_path / "raw.tsv.gz"
    with gzip.open(raw, "wt") as out:
        out.write("\t".join(HEADER) + "\n")
        for acc, seq_id, length, seq_hash, taxid in rows:
            out.write(f"{acc}\t{seq_id}\ttitle of {acc}\t{length}\t{seq_hash}\t{taxid}\t\t\t\t\n")
    wgs = tmp_path / "wgs.selected.tsv"
    wgs.write_text("accession\ttax_id\n" + "".join(f"GCA_{t}.1\t{t}\n" for t in wgs_taxids))
    checks = tmp_path / "wgs.sequence_filters.genomes.tsv"
    checks.write_text("genome\tstatus\n" + "".join(
        f"GCA_{t}.1\t{'FAIL:long_contig_fraction' if t in wgs_failed else 'PASS'}\n"
        for t in wgs_taxids))
    sequences = tmp_path / "wgs.sequence_accessions.txt.gz"
    with gzip.open(sequences, "wt") as handle:
        handle.writelines(a + "\n" for a in wgs_sequences)
    out = tmp_path / "out"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--input", str(raw), "--filters", json.dumps(filters),
         "--exclude-selected", str(wgs), "--exclude-checks", str(checks),
         "--exclude-sequences", str(sequences),
         "--taxdump", str(taxdump), "--source", "core_nt",
         "--chunk-size", str(chunk_size), "--subset-n", str(subset),
         "--passed", str(tmp_path / "passed.tsv.gz"), "--log", str(tmp_path / "log.tsv"),
         "--selected", str(tmp_path / "selected.tsv"), "--chunks", str(out)],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    with gzip.open(tmp_path / "passed.tsv.gz", "rt") as handle:
        passed = list(csv.DictReader(handle, delimiter="\t"))
    log = dict(line.rstrip("\n").split("\t") for line in open(tmp_path / "log.tsv"))
    return passed, log


V3 = {"min_length": 20, "collapse_identical": True, "exclude_pdb": True,
      "exclude_taxa_of": ["wgs_eukaryota"]}


def test_v3_filters_in_order(tmp_path):
    rows = [
        ("A1.1", "gb|A1.1|", 500, "H1", 11),   # kept
        ("A2.1", "gb|A2.1|", 15, "H2", 11),    # too short
        ("A3.1", "gb|A3.1|", 500, "H1", 11),   # identical to A1.1, same taxID
        ("A4.1", "gb|A4.1|", 500, "H1", 12),   # identical, other taxID: kept
        ("1ABC_A", "pdb|1ABC|A", 300, "H5", 11),  # PDB entry
        ("A6.1", "gb|A6.1|", 500, "H6", 13),   # taxID 13 has a WGS genome
        ("A7.1", "gb|A7.1|", 500, "H7", 555),  # taxID unknown to the taxonomy
    ]
    passed, log = run(tmp_path, rows, V3, wgs_taxids=[13])
    assert [r["accession"] for r in passed] == ["A1.1", "A4.1"]
    assert log == {"step": "sequences_remaining", "input": "7", "min_length": "6",
                   "collapse_identical": "5", "exclude_pdb": "4", "exclude_taxa_of": "3",
                   "taxid_in_taxonomy": "2"}


def test_exclusion_is_by_exact_taxid_as_in_v3(tmp_path):
    # The WGS genome is filed under species 11: the subspecies 12 sequence stays.
    rows = [("A1.1", "gb|A1.1|", 500, "H1", 11), ("A2.1", "gb|A2.1|", 500, "H2", 12)]
    passed, _ = run(tmp_path, rows, V3, wgs_taxids=[11])
    assert [r["accession"] for r in passed] == ["A2.1"]
    assert passed[0]["species_taxid"] == "11"


def test_chunks_and_selected(tmp_path):
    rows = [(f"A{i}.1", f"gb|A{i}.1|", 100 + i, f"H{i}", 11) for i in range(5)]
    passed, _ = run(tmp_path, rows, V3, chunk_size=2)
    assert [r["chunk"] for r in passed] == ["core_nt_chunk0001"] * 2 + \
        ["core_nt_chunk0002"] * 2 + ["core_nt_chunk0003"]
    selected = list(csv.DictReader(open(tmp_path / "selected.tsv"), delimiter="\t"))
    assert [s["accession"] for s in selected] == [
        "core_nt_chunk0001", "core_nt_chunk0002", "core_nt_chunk0003"]
    assert (tmp_path / "out" / "core_nt_chunk0002.txt").read_text() == "A2.1\nA3.1\n"


def test_subset_is_reproducible(tmp_path):
    rows = [(f"A{i}.1", f"gb|A{i}.1|", 100, f"H{i}", 11) for i in range(20)]
    first, log = run(tmp_path, rows, V3, subset=5)
    (tmp_path / "taxdump").rename(tmp_path / "taxdump_old")
    (tmp_path / "out").rename(tmp_path / "out_old")
    second, _ = run(tmp_path, rows, V3, subset=5)
    assert len(first) == 5 and first == second
    assert log["subset"] == "5"


def test_merged_taxid_is_replaced_by_current_one(tmp_path):
    # 99 was merged into 13: kept, under 13 (the release's taxonomy has no 99).
    rows = [("A1.1", "gb|A1.1|", 500, "H1", 99)]
    passed, _ = run(tmp_path, rows, V3)
    assert passed[0]["taxid"] == "13"
    assert passed[0]["species_taxid"] == "13"


def test_sequences_of_genomes_are_excluded_by_accession(tmp_path):
    # The first full build: a genome's organelle record (here NC_1.1) sits in
    # wgs_eukaryota under the assembly's taxID (11) and in core_nt under its
    # own (12, a subspecies), so exclude_taxa_of keeps it; by accession it goes.
    rows = [("NC_1.1", "ref|NC_1.1|", 500, "H1", 12),
            ("A2.1", "gb|A2.1|", 500, "H2", 12)]
    filters = dict(V3, exclude_sequences_of=["wgs_eukaryota"])
    passed, log = run(tmp_path, rows, filters, wgs_taxids=[11],
                      wgs_sequences=["NC_1.1", "CM_9.1"])
    assert [r["accession"] for r in passed] == ["A2.1"]
    assert log["exclude_taxa_of"] == "2" and log["exclude_sequences_of"] == "1"


def test_taxon_of_a_rejected_genome_keeps_its_core_nt_sequences(tmp_path):
    rows = [("A1.1", "gb|A1.1|", 500, "H1", 11), ("B1.1", "gb|B1.1|", 500, "H2", 13)]
    # both taxa have a selected genome; the one of taxon 13 failed stage 2
    passed, _ = run(tmp_path, rows, V3, wgs_taxids=(11, 13), wgs_failed=(13,))
    assert [r["accession"] for r in passed] == ["B1.1"]
