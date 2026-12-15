"""core_nt extraction: one pass per volume, then one join per chunk."""

import gzip
import subprocess
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src" / "blast_db"


def rows(*ids):
    """blastdbcmd -outfmt '%a<tab>%t<tab>%s': one row per accession."""
    return "".join(f"{i}\tsome title\tACGTAC\n" for i in ids)


def fasta(*ids):
    """What a chunk's FASTA holds for these accessions."""
    return "".join(f">{i} some title\nACGTAC\n" for i in ids)


def split(tmp_path, volume, text):
    out = tmp_path / "parts" / volume
    result = subprocess.run(
        [sys.executable, str(SRC / "split_volume.py"), "--chunks", str(tmp_path / "chunks"),
         "--outdir", str(out), "--counts", str(out / "counts.tsv")],
        input=text, capture_output=True, text=True)
    return result, out


def setup_chunks(tmp_path):
    chunks = tmp_path / "chunks"
    chunks.mkdir()
    (chunks / "db_chunk0001.txt").write_text("A.1\nB.1\n")
    (chunks / "db_chunk0002.txt").write_text("C.1\n")


def join(tmp_path, chunk):
    counts = [str(p) for p in sorted((tmp_path / "parts").glob("*/counts.tsv"))]
    output = tmp_path / f"{chunk}.fna.gz"
    result = subprocess.run(
        [sys.executable, str(SRC / "join_chunk.py"), "--chunk", chunk,
         "--ids", str(tmp_path / "chunks" / f"{chunk}.txt"), "--counts", *counts,
         "--output", str(output)], capture_output=True, text=True)
    return result, output


def test_volumes_are_sorted_into_chunks_and_joined(tmp_path):
    setup_chunks(tmp_path)
    r1, out1 = split(tmp_path, "00", rows("A.1", "X.1", "C.1"))   # X.1 not selected
    r2, out2 = split(tmp_path, "01", rows("B.1", "B.1"))          # B.1 twice: kept once
    assert r1.returncode == 0 and r2.returncode == 0, r1.stderr + r2.stderr
    assert (out1 / "counts.tsv").read_text() == "chunk\tsequences\ndb_chunk0001\t1\ndb_chunk0002\t1\n"
    assert (out2 / "counts.tsv").read_text() == "chunk\tsequences\ndb_chunk0001\t1\n"
    result, output = join(tmp_path, "db_chunk0001")
    assert result.returncode == 0, result.stderr
    with gzip.open(output, "rt") as handle:  # parts of both volumes, one gzip
        assert handle.read() == fasta("A.1", "B.1")


def test_join_fails_when_a_selected_sequence_is_missing(tmp_path):
    setup_chunks(tmp_path)
    split(tmp_path, "00", rows("A.1", "C.1"))  # B.1 is in no volume
    result, output = join(tmp_path, "db_chunk0001")
    assert result.returncode != 0
    assert "2 sequences selected, 1 found" in result.stderr
    assert not output.exists()


def test_split_stops_when_no_id_matches(tmp_path):
    setup_chunks(tmp_path)
    result, _ = split(tmp_path, "00", rows("gi|1|", "gi|2|"))
    assert result.returncode != 0 and "ID format mismatch" in result.stderr


def test_accessions_sharing_one_sequence_are_all_kept(tmp_path):
    # The database stores an identical sequence once with all its accessions;
    # in rows, each accession has its own row, and each selected one is kept.
    setup_chunks(tmp_path)
    split(tmp_path, "00", "A.1\tspecies one\tGGGG\nB.1\tspecies two\tGGGG\nC.1\t\tTT\n")
    result, output = join(tmp_path, "db_chunk0001")
    assert result.returncode == 0, result.stderr
    with gzip.open(output, "rt") as handle:
        assert handle.read() == ">A.1 species one\nGGGG\n>B.1 species two\nGGGG\n"
    with gzip.open(tmp_path / "parts" / "00" / "db_chunk0002.fna.gz", "rt") as handle:
        assert handle.read() == ">C.1\nTT\n"  # no title: no trailing space
