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
