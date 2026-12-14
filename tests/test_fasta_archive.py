"""Stage 1 of fasta_archive sources such as PhyloNorway (src/fasta_archive/)."""

import csv
import gzip
import hashlib
import io
import subprocess
import sys
import tarfile
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src" / "fasta_archive"

# root 1 -> Eukaryota 2759 -> genus 10 -> species 11, 13, 14
TREE = {1: (1, "no rank"), 2759: (1, "superkingdom"), 10: (2759, "genus"),
        11: (10, "species"), 13: (10, "species"), 14: (10, "species")}


def make_archive(tmp_path, files, part_size=60):
    """tar.gz of {name: fasta text}, split into parts; returns (parts, md5)."""
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        for name, text in files.items():
            data = text.encode()
            info = tarfile.TarInfo(f"some/folder/{name}")
            info.size, info.mtime = len(data), 1748131200  # 2025-05-25
            tar.addfile(info, io.BytesIO(data))
    blob = buffer.getvalue()
    parts = []
    for i in range(0, len(blob), part_size):
        part = tmp_path / f"archive.tar.gz.part_{i // part_size:04d}"
        part.write_bytes(blob[i:i + part_size])
        parts.append(str(part))
    return parts, hashlib.md5(blob).hexdigest()


def unpack(tmp_path, parts, md5):
    out = tmp_path / "cache"
    result = subprocess.run(
        [sys.executable, str(SRC / "unpack.py"), "--parts", *parts, "--md5", md5,
         "--outdir", str(out), "--index", str(out / "sequences.tsv.gz"),
         "--manifest", str(out / "genomes.tsv"), "--date", str(out / "ARCHIVE_DATE")],
        capture_output=True, text=True)
    return result, out


FILES = {
    "ERR1.renamed.fasta": ">ERR1_PN000001.1 x\nACGTACGT\nACGT\n>ERR1_PN000002.1\nAAAA\n",
    "ERR2.renamed.fasta": ">ERR2_PN000001.1\nCCCCCC\n",
}


def test_unpack_checks_md5_and_indexes_sequences(tmp_path):
    parts, md5 = make_archive(tmp_path, FILES)
    assert len(parts) > 1
    result, out = unpack(tmp_path, parts, md5)
    assert result.returncode == 0, result.stderr
    with gzip.open(out / "genomes" / "ERR1.fna.gz", "rt") as handle:
        assert handle.read() == FILES["ERR1.renamed.fasta"]
    with gzip.open(out / "sequences.tsv.gz", "rt") as handle:
        index = handle.read().splitlines()
    assert index == ["genome\tsequence_id\tlength", "ERR1\tERR1_PN000001.1\t12",
                     "ERR1\tERR1_PN000002.1\t4", "ERR2\tERR2_PN000001.1\t6"]
    assert (out / "genomes.tsv").read_text().splitlines()[1:] == [
        "ERR1\tERR1.fna.gz\t2\t16", "ERR2\tERR2.fna.gz\t1\t6"]
    assert (out / "ARCHIVE_DATE").read_text().strip() == "2025-05-25"


def test_unpack_refuses_a_wrong_md5(tmp_path):
    parts, _ = make_archive(tmp_path, FILES)
    result, out = unpack(tmp_path, parts, "0" * 32)
    assert result.returncode != 0
    assert "MD5 mismatch" in result.stderr
    assert not (out / "genomes.tsv").exists()


def select(tmp_path, index_rows, acc_rows, fixes=None, subset=0):
    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()
    (taxdump / "nodes.dmp").write_text(
        "".join(f"{t}\t|\t{p}\t|\t{r}\t|\n" for t, (p, r) in TREE.items()))
    (taxdump / "names.dmp").write_text(
        "".join(f"{t}\t|\tname{t}\t|\t\t|\tscientific name\t|\n" for t in TREE))
    (taxdump / "merged.dmp").write_text("99\t|\t13\t|\n")
    index = tmp_path / "sequences.tsv.gz"
    with gzip.open(index, "wt") as out:
        out.write("genome\tsequence_id\tlength\n")
        out.writelines("\t".join(map(str, r)) + "\n" for r in index_rows)
    acc = tmp_path / "acc.gz"
    with gzip.open(acc, "wt") as out:
        out.write("accession\taccession.version\ttaxid\n")
        out.writelines("\t".join(map(str, r)) + "\n" for r in acc_rows)
    command = [sys.executable, str(SRC / "assign_taxids.py"), "--index", str(index),
               "--acc2taxid", str(acc), "--taxdump", str(taxdump), "--sort-memory", "50M",
               "--threads", "1", "--subset-n", str(subset), "--subset-seed", "1",
               "--passed", str(tmp_path / "passed.tsv.gz"),
               "--excluded", str(tmp_path / "excluded"),
               "--selected", str(tmp_path / "selected.tsv"),
               "--taxid-changes", str(tmp_path / "changes.tsv"),
               "--log", str(tmp_path / "log.tsv")]
    if fixes:
        (tmp_path / "fix.tsv").write_text("".join(f"{a}\t{b}\n" for a, b in fixes.items()))
        command += ["--taxid-fixes", str(tmp_path / "fix.tsv")]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    with gzip.open(tmp_path / "passed.tsv.gz", "rt") as handle:
        passed = {r["accession"]: r for r in csv.DictReader(handle, delimiter="\t")}
    with open(tmp_path / "selected.tsv") as handle:
        selected = {r["accession"]: r for r in csv.DictReader(handle, delimiter="\t")}
    log = dict(line.rstrip("\n").split("\t") for line in open(tmp_path / "log.tsv"))
    return passed, selected, log


def test_taxids_fixes_merged_and_unknown(tmp_path):
    index = [("S1", "S1_1.1", 500), ("S1", "S1_2.1", 300), ("S1", "S1_3.1", 200),
             ("S2", "S2_1.1", 400), ("S3", "S3_1.1", 100)]
    acc = [("S1_1", "S1_1.1", 11), ("S1_2", "S1_2.1", 4242),  # S1_3: no taxID
           ("S2_1", "S2_1.1", 99),                              # merged into 13
           ("S3_1", "S3_1.1", 555)]                             # not in the taxonomy
    passed, selected, log = select(tmp_path, index, acc, fixes={"4242": "14"})
    assert {k: v["taxid"] for k, v in passed.items()} == {
        "S1_1.1": "11", "S1_2.1": "14", "S2_1.1": "13"}
    assert set(selected) == {"S1", "S2"}  # S3 has no sequence left
    assert selected["S1"]["sequences"] == "3" and selected["S1"]["sequences_kept"] == "2"
    assert selected["S2"]["tax_id"] == "13"
    assert (tmp_path / "excluded" / "S1.txt").read_text() == "S1_3.1\n"
    assert (tmp_path / "excluded" / "S2.txt").read_text() == ""
    assert log["input"] == "5" and log["has_taxid"] == "4"
    assert log["taxid_in_taxonomy"] == "3" and log["genomes_without_sequences_kept"] == "1"
    changes = (tmp_path / "changes.tsv").read_text()
    assert "99\t13\tmerged\t1" in changes and "4242\t14\tfix\t1" in changes
    assert "555\t\tnot_in_taxonomy\t1" in changes and "\t\tno_taxid\t1" in changes


def test_fasta_ids_without_version_join_on_accession(tmp_path):
    index = [("S1", "S1_1", 500), ("S1", "S1_2", 300)]
    acc = [("S1_1", "S1_1.1", 11), ("S1_2", "S1_2.1", 13)]
    passed, _, _ = select(tmp_path, index, acc)
    assert {k: v["taxid"] for k, v in passed.items()} == {"S1_1": "11", "S1_2": "13"}


def test_subset_keeps_only_the_chosen_genomes(tmp_path):
    index = [(f"S{i}", f"S{i}_1.1", 500) for i in range(6)]
    acc = [(f"S{i}_1", f"S{i}_1.1", 11) for i in range(6)]
    passed, selected, log = select(tmp_path, index, acc, subset=2)
    assert len(selected) == 2
    assert {r["genome"] for r in passed.values()} == set(selected)
    assert log["subset"] == "2"
