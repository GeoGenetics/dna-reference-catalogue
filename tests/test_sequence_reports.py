"""Sequence reports: NCBI's batch answer stops at a cap per genome (src/sequence_reports.py)."""

import gzip
import os
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "src" / "sequence_reports.py"

# A fake `datasets` with pages of 3: genome A has 8 sequences, B has 2. Like
# NCBI at times, a request for several genomes (--inputfile) stops A's answer
# after 2 full pages (6); a request for one genome returns all of them.
FAKE = """#!/bin/bash
emit() { for i in $(seq 1 $2); do echo "{\\"assembly_accession\\": \\"$1\\", \\"genbank_accession\\": \\"$1_s$i\\"}"; done; }
size() { case $1 in A) echo 8;; B) echo 2;; esac; }
if [ "$4" = "--inputfile" ]; then
  while read acc; do n=$(size $acc); [ $n -gt 6 ] && n=6; emit $acc $n; done < "$5"
else
  emit $4 $(size $4)
fi
"""


def test_capped_genomes_are_fetched_again_on_their_own(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "datasets"
    fake.write_text(FAKE)
    fake.chmod(0o755)
    selected = tmp_path / "selected.tsv"
    selected.write_text("accession\nA\nB\n")
    outdir = tmp_path / "batch_1"
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")
    env.pop("NCBI_API_KEY", None)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--selected", str(selected), "--batch", "1",
         "--batch-size", "10", "--outdir", str(outdir), "--page", "3"],
        capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stderr
    with gzip.open(outdir / "A.jsonl.gz", "rt") as handle:
        assert len(handle.read().splitlines()) == 8  # complete, not cut off at 6
    with gzip.open(outdir / "B.jsonl.gz", "rt") as handle:
        assert len(handle.read().splitlines()) == 2
    assert "1 fetched again" in result.stdout


# Fails on its first call after 2 lines (like NCBI's answer breaking off),
# answers fully on the second.
FLAKY = """#!/bin/bash
count="$(dirname "$0")/calls"; n=$(( $(cat "$count" 2>/dev/null || echo 0) + 1 )); echo $n > "$count"
emit() { for i in $(seq 1 $2); do echo "{\\"assembly_accession\\": \\"$1\\"}"; done; }
if [ $n -eq 1 ]; then emit A 2; echo "Error: connection reset" >&2; exit 1; fi
while read acc; do emit $acc 2; done < "$5"
"""


def test_broken_batch_answer_is_tried_again(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "datasets"
    fake.write_text(FLAKY)
    fake.chmod(0o755)
    selected = tmp_path / "selected.tsv"
    selected.write_text("accession\nA\nB\n")
    outdir = tmp_path / "batch_1"
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")
    env.pop("NCBI_API_KEY", None)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--selected", str(selected), "--batch", "1",
         "--batch-size", "10", "--outdir", str(outdir), "--wait", "0"],
        capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stderr
    assert "attempt 1 of 3 failed: datasets exit code 1 after 2 lines" in result.stdout
    assert "connection reset" in result.stdout
    for acc in "AB":
        with gzip.open(outdir / f"{acc}.jsonl.gz", "rt") as handle:
            assert len(handle.read().splitlines()) == 2
    assert not (outdir / "datasets.stderr").exists()


def test_fragmented_genomes_are_skipped(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "datasets"
    fake.write_text(FAKE)
    fake.chmod(0o755)
    selected = tmp_path / "selected.tsv"
    selected.write_text("accession\nA\nB\n")
    table = tmp_path / "best.tsv"
    table.write_text("accession\tassembly_level\tnumber_of_contigs\n"
                     "A\tChromosome\t50000\nB\tScaffold\t30000\n")
    outdir = tmp_path / "batch_1"
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")
    env.pop("NCBI_API_KEY", None)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--selected", str(selected), "--batch", "1",
         "--batch-size", "10", "--outdir", str(outdir), "--page", "3",
         "--table", str(table), "--skip-over", "20000"],
        capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stderr
    assert (outdir / "A.jsonl.gz").exists()          # chromosome level: always a report
    assert not (outdir / "B.jsonl.gz").exists()      # fragmented scaffolds: skipped
    assert (outdir / "skipped.txt").read_text() == "B\n"
    assert (outdir / "missing.txt").read_text() == ""
    assert "1 skipped" in result.stdout
