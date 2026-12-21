"""Long-contig fraction and its genome check (src/sequence_filters)."""

import gzip
import subprocess
import sys
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parents[1] / "src" / "sequence_filters"
sys.path.insert(0, str(SRC))

from long_contigs import long_contig_bases  # noqa: E402

# chr1: 10 bases, NNN, 4 bases, split over lines; chr2: 6 bases with an N run
# at a line end and the next line's start; chr3: 3 bases.
FASTA = (">chr1 desc\nACGTACGT\nACNNNAC\nGT\n"
         ">chr2\nAAAN\nNCC\nC\n"
         ">chr3\nacg\n")


@pytest.fixture(params=[False, True], ids=["plain", "gzip"])
def fasta(tmp_path, request):
    if request.param:
        path = tmp_path / "g.fna.gz"
        with gzip.open(path, "wt") as handle:
            handle.write(FASTA)
    else:
        path = tmp_path / "g.fna"
        path.write_text(FASTA)
    return path


def test_split_at_n(fasta):
    # contigs: 10, 4 | 3, 3 | 3  -> 23 bases
    assert long_contig_bases(fasta, 4) == (14, 23)
    assert long_contig_bases(fasta, 5) == (10, 23)
    assert long_contig_bases(fasta, 3) == (23, 23)


def test_sequences_as_given(fasta):
    # sequences: chr1 17 long (14 bases), chr2 8 long (6), chr3 3 long (3)
    assert long_contig_bases(fasta, 10, split_at_n=False) == (14, 23)
    assert long_contig_bases(fasta, 8, split_at_n=False) == (20, 23)


def run_check(tmp_path, fasta, settings):
    fai = tmp_path / "final.fai"
    fai.write_text("chr1\t17\t0\t60\t61\n")
    first = tmp_path / "first.tsv"
    first.write_text("sequences_before\tbp_before\n3\t28\n")
    out = tmp_path / "check.tsv"
    subprocess.run([sys.executable, str(SRC / "genome_check.py"), "--genome", "G",
                    "--fai", str(fai), "--first-step-summary", str(first),
                    "--min-sequences", "1", "--min-bp", "1", "--raw", str(fasta),
                    "--long-contigs", settings, "--output", str(out)], check=True)
    header, row = out.read_text().splitlines()
    return dict(zip(header.split("\t"), row.split("\t")))


def test_genome_check(tmp_path, fasta):
    row = run_check(tmp_path, fasta, '{"min_length": 4, "min_fraction": 0.6}')
    assert (row["long_contig_fraction"], row["status"]) == ("0.6087", "PASS")
    row = run_check(tmp_path, fasta, '{"min_length": 5, "min_fraction": 0.6}')
    assert row["status"] == "FAIL:long_contig_fraction"
    row = run_check(tmp_path, fasta, "")  # not configured
    assert (row["long_contig_fraction"], row["status"]) == ("", "PASS")
