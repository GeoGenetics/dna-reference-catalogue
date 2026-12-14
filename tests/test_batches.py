import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import download_batch  # noqa: E402
from batches import batch_slice, n_batches, read_genomes  # noqa: E402


def test_batches_cover_every_genome_once():
    genomes = [f"G{i}" for i in range(11)]
    size = 4
    batches = [batch_slice(genomes, b, size) for b in range(1, n_batches(len(genomes), size) + 1)]
    assert [len(b) for b in batches] == [4, 4, 3]
    assert sum(batches, []) == genomes
    assert batch_slice(genomes, 4, size) == []
    assert n_batches(0, 4) == 0
    with pytest.raises(ValueError):
        batch_slice(genomes, 0, size)


def test_read_genomes_keeps_file_order(tmp_path):
    selected = tmp_path / "selected.tsv"
    selected.write_text("accession\ttaxid\nGCF_2.1\t1\nGCA_1.1\t2\n")
    assert read_genomes(selected) == ["GCF_2.1", "GCA_1.1"]


def test_download_batch_skips_cached_and_writes_marker(tmp_path, monkeypatch):
    selected = tmp_path / "selected.tsv"
    selected.write_text("accession\nA.1\nB.1\nC.1\n")
    cache = tmp_path / "cache"
    cache.mkdir()
    (cache / "A.1.fna.gz").write_text("cached")
    fetched = []

    def fake_download(accession, output):
        fetched.append(accession)
        Path(output).write_text("new")

    monkeypatch.setattr(download_batch, "download", fake_download)
    output = tmp_path / "batches" / "1.downloaded.tsv"
    monkeypatch.setattr(sys, "argv", ["download_batch.py", "--selected", str(selected),
                                      "--batch", "1", "--batch-size", "2",
                                      "--cache", str(cache), "--output", str(output)])
    download_batch.main()
    assert fetched == ["B.1"]  # A.1 was cached; C.1 is in batch 2
    assert output.read_text() == "accession\tstatus\nA.1\tcached\nB.1\tdownloaded\n"


def test_download_batch_fails_without_marker(tmp_path, monkeypatch):
    selected = tmp_path / "selected.tsv"
    selected.write_text("accession\nA.1\nB.1\n")
    cache = tmp_path / "cache"
    cache.mkdir()

    def fake_download(accession, output):
        if accession == "A.1":
            raise RuntimeError("NCBI says no")
        Path(output).write_text("new")

    monkeypatch.setattr(download_batch, "download", fake_download)
    monkeypatch.setattr(download_batch.time, "sleep", lambda s: None)
    output = tmp_path / "1.downloaded.tsv"
    monkeypatch.setattr(sys, "argv", ["download_batch.py", "--selected", str(selected),
                                      "--batch", "1", "--batch-size", "2",
                                      "--cache", str(cache), "--output", str(output)])
    with pytest.raises(SystemExit):
        download_batch.main()
    assert not output.exists()
    assert (cache / "B.1.fna.gz").exists()  # the others are still downloaded
