"""Shard plan -> shards -> check -> sequence table -> validation, end to end.

These steps now sort on disk instead of holding every sequence in memory
(a source can have hundreds of millions). Needs samtools and bgzip.
"""

import csv
import gzip
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parents[1] / "src"
pytestmark = pytest.mark.skipif(not (shutil.which("samtools") and shutil.which("bgzip")),
                                reason="needs samtools and bgzip")


def py(*args):
    result = subprocess.run([sys.executable, *map(str, args)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return result


def make_source(tmp_path, n_genomes=5, max_seqs=40):
    """Genomes G1..Gn with 1..max_seqs sequences of random lengths."""
    rng = random.Random(1)
    data = tmp_path / "work" / "src"
    genome_dir = data / "genomes"
    genome_dir.mkdir(parents=True)
    report = ["genome\tsequences_raw\tbp_raw\tsequences_final\tbp_final\tstatus"]
    selected = ["accession\ttax_id\tspecies_taxid"]
    total = {"seqs": 0, "bp": 0}
    for g in range(1, n_genomes + 1):
        genome = f"G{g}"
        records, headers, bp = [], [], 0
        for i in range(rng.randint(1, max_seqs)):
            length = rng.randint(50, 400)
            seq = "".join(rng.choice("ACGT") for _ in range(length))
            sid = f"S{g}_{i}.1"
            records.append(f">{sid} piece {i} of {genome}\n" +
                           "\n".join(seq[j:j + 60] for j in range(0, length, 60)) + "\n")
            headers.append(f"{sid} piece {i} of {genome}\n")
            bp += length
        fasta = genome_dir / f"{genome}.fas"
        fasta.write_text("".join(records))
        subprocess.run(["bgzip", "-f", str(fasta)], check=True)
        subprocess.run(["samtools", "faidx", f"{fasta}.gz"], check=True)
        with gzip.open(genome_dir / f"{genome}.headers.tsv.gz", "wt") as h:
            h.writelines(headers)
        status = "PASS" if g != 3 else "FAIL:long_contig_fraction"  # one rejected
        report.append(f"{genome}\t{len(records)}\t{bp}\t{len(records)}\t{bp}\t{status}")
        selected.append(f"{genome}\t{10 + g}\t{10 + g}")
        if status == "PASS":
            total["seqs"] += len(records)
            total["bp"] += bp
    meta = tmp_path / "metadata"
    meta.mkdir()
    (meta / "src.sequence_filters.genomes.tsv").write_text("\n".join(report) + "\n")
    (meta / "src.selected.tsv").write_text("\n".join(selected) + "\n")
    (meta / "src.sequence_filters.log.tsv").write_text(
        f"metric\tvalue\nsequences_final_passed\t{total['seqs']}\n"
        f"bp_final_passed\t{total['bp']}\n")
    return data, meta, total


def plan(tmp_path, data, meta, max_sequences=25, seed=7):
    out = tmp_path / f"plan{seed}.tsv.gz"
    py(SRC / "shards" / "plan_shards.py", "--genomes-report",
       meta / "src.sequence_filters.genomes.tsv", "--genome-dir", data / "genomes",
       "--max-bytes", 10 ** 9, "--max-sequences", max_sequences, "--line-width", 60,
       "--seed", seed, "--plan", out, "--shards", tmp_path / f"shards{seed}.tsv")
    with gzip.open(out, "rt") as h:
        rows = list(csv.DictReader(h, delimiter="\t"))
    return out, tmp_path / f"shards{seed}.tsv", rows


def test_plan(tmp_path):
    data, meta, total = make_source(tmp_path)
    _, shards, rows = plan(tmp_path, data, meta)
    assert len(rows) == total["seqs"]
    assert not any(r["genome"] == "G3" for r in rows)            # rejected genome left out
    assert len({r["sequence_id"] for r in rows}) == len(rows)
    assert [(r["genome"], r["sequence_id"]) for r in rows] == \
        sorted((r["genome"], r["sequence_id"]) for r in rows)    # sorted for later steps
    counts = {}
    for r in rows:
        counts[r["shard"]] = counts.get(r["shard"], 0) + 1
    assert max(counts.values()) < 25 and len(counts) > 1
    # mixed: a shard holds sequences of several genomes
    assert any(len({r["genome"] for r in rows if r["shard"] == s}) > 1 for s in counts)
    # the same seed gives the same plan; another seed another one
    assert plan(tmp_path, data, meta)[2] == rows
    assert plan(tmp_path, data, meta, seed=8)[2] != rows


def test_duplicate_sequence_id_is_refused(tmp_path):
    data, meta, _ = make_source(tmp_path)
    fai1 = (data / "genomes" / "G1.fas.gz.fai").read_text().splitlines()[0]
    with open(data / "genomes" / "G2.fas.gz.fai", "a") as h:
        h.write(fai1 + "\n")
    result = subprocess.run(
        [sys.executable, str(SRC / "shards" / "plan_shards.py"), "--genomes-report",
         str(meta / "src.sequence_filters.genomes.tsv"), "--genome-dir", str(data / "genomes"),
         "--max-bytes", "1000000000", "--max-sequences", "25", "--line-width", "60",
         "--seed", "7", "--plan", str(tmp_path / "p.tsv.gz"),
         "--shards", str(tmp_path / "s.tsv")], capture_output=True, text=True)
    assert result.returncode != 0 and "is in both G1 and G2" in result.stderr


def build_all(tmp_path, data, plan_file, shards_file, max_sequences=25):
    shard_dir = data / "shards"
    shard_dir.mkdir(exist_ok=True)
    numbers = [r["shard"] for r in csv.DictReader(open(shards_file), delimiter="\t")]
    for n in numbers:
        fasta = shard_dir / f"src.{n}.fas.gz"
        py(SRC / "shards" / "build_shard.py", "--plan", plan_file, "--shard", n,
           "--genome-dir", data / "genomes", "--line-width", 60, "--max-bytes", 10 ** 9,
           "--max-sequences", max_sequences, "--output", fasta, "--stats", shard_dir / f"src.{n}.stats.tsv")
        subprocess.run(["samtools", "faidx", str(fasta)], check=True)
    return shard_dir, numbers


def check(tmp_path, data, plan_file, shards_file):
    return subprocess.run(
        [sys.executable, str(SRC / "shards" / "check_shards.py"), "--plan", str(plan_file),
         "--shards", str(shards_file), "--shard-dir", str(data / "shards"), "--source", "src",
         "--max-bytes", "1000000000", "--max-sequences", "25",
         "--summary", str(tmp_path / "summary.tsv")], capture_output=True, text=True)


def test_shards_check_table_and_validation(tmp_path):
    data, meta, total = make_source(tmp_path)
    plan_file, shards_file, rows = plan(tmp_path, data, meta)
    shard_dir, numbers = build_all(tmp_path, data, plan_file, shards_file)

    result = check(tmp_path, data, plan_file, shards_file)
    assert result.returncode == 0, result.stderr
    assert f"{total['seqs']} of {total['seqs']} planned" in result.stdout

    taxonomy = tmp_path / "taxonomy" / "ncbi"
    taxonomy.mkdir(parents=True)
    py(SRC / "annotation" / "sequence_table.py", "--plan", plan_file,
       "--selected", meta / "src.selected.tsv", "--genome-dir", data / "genomes",
       "--sequences", meta / "src.sequences.tsv.gz", "--acc2taxid", taxonomy / "src.acc2taxid.gz",
       "--organelles", meta / "src.organelles.tsv", "--log", meta / "src.sequences.log.tsv")
    with gzip.open(meta / "src.sequences.tsv.gz", "rt") as h:
        table = list(csv.DictReader(h, delimiter="\t"))
    assert [r["sequence_id"] for r in table] == [r["sequence_id"] for r in rows]
    assert table[0]["header"].startswith("piece ")
    with gzip.open(taxonomy / "src.acc2taxid.gz", "rt") as h:
        a2t = [line.rstrip("\n").split("\t") for line in h][1:]
    assert [r[1] for r in a2t] == sorted(r["sequence_id"] for r in rows)
    assert a2t[0][0] == a2t[0][1].split(".")[0]
    assert dict(l.split("\t") for l in open(meta / "src.sequences.log.tsv").read().split("\n")
                if l)["sequences"] == str(total["seqs"])

    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()
    (taxdump / "nodes.dmp").write_text("".join(f"{t}\t|\t1\t|\tspecies\t|\n"
                                               for t in [1] + list(range(11, 16))))
    out = tmp_path / "validation.tsv"
    py(SRC / "release" / "validate.py", "--build", tmp_path, "--data-dir", tmp_path / "work",
       "--sources", "src", "--taxdump", taxdump, "--max-bytes", 10 ** 9,
       "--max-sequences", 25, "--line-width", 60, "--output", out)
    results = {(r["check"], r["source"]): r for r in
               csv.DictReader(open(out), delimiter="\t")}
    assert all(r["status"] == "PASS" for r in results.values()), results
    assert results[("unique_ids", "all")]["detail"] == f"{total['seqs']} sequence IDs, all unique"
    assert not (tmp_path / "validation.tsv.tmp").exists()

    # A sequence in the wrong shard, and one twice: check and validation fail.
    first, second = numbers[0], numbers[1]
    with open(shard_dir / f"src.{first}.fas.gz.fai") as h:
        moved = h.readline()
    with open(shard_dir / f"src.{second}.fas.gz.fai", "a") as h:
        h.write(moved)
    result = check(tmp_path, data, plan_file, shards_file)
    assert result.returncode != 0 and "not planned there" in result.stderr
    py(SRC / "release" / "validate.py", "--build", tmp_path, "--data-dir", tmp_path / "work",
       "--sources", "src", "--taxdump", taxdump, "--max-bytes", 10 ** 9,
       "--max-sequences", 25, "--line-width", 60, "--output", out)
    results = {(r["check"], r["source"]): r for r in
               csv.DictReader(open(out), delimiter="\t")}
    assert results[("unique_ids", "all")]["status"] == "FAIL"
    assert "1 duplicates" in results[("unique_ids", "all")]["detail"]


def test_unsorted_plan_is_refused(tmp_path):
    data, meta, _ = make_source(tmp_path)
    plan_file, _, rows = plan(tmp_path, data, meta)
    with gzip.open(plan_file, "wt") as h:
        h.write("sequence_id\tgenome\tlength\tfasta_bytes\tshard\n")
        for r in reversed(rows):
            h.write("\t".join(r.values()) + "\n")
    result = subprocess.run(
        [sys.executable, str(SRC / "annotation" / "sequence_table.py"), "--plan", str(plan_file),
         "--selected", str(meta / "src.selected.tsv"), "--genome-dir", str(data / "genomes"),
         "--sequences", str(tmp_path / "s.tsv.gz"), "--acc2taxid", str(tmp_path / "a.gz"),
         "--organelles", str(tmp_path / "o.tsv"), "--log", str(tmp_path / "l.tsv")],
        capture_output=True, text=True)
    assert result.returncode != 0 and "not sorted" in result.stderr
