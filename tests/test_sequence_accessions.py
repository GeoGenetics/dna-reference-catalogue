import gzip
import json
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "src" / "annotation" / "sequence_accessions.py"


def test_both_accessions_of_every_sequence(tmp_path):
    batch = tmp_path / "batch_1"
    batch.mkdir()
    reports = {
        "GCF_1.1": [{"genbank_accession": "CM1.1", "refseq_accession": "NC_1.1"},
                    {"genbank_accession": "CM2.1", "refseq_accession": "NC_2.1"}],
        "GCA_2.1": [{"genbank_accession": "JA3.1"}],  # GenBank only
    }
    for genome, rows in reports.items():
        with gzip.open(batch / f"{genome}.jsonl.gz", "wt") as out:
            out.writelines(json.dumps(r) + "\n" for r in rows)
    (batch / "missing.txt").write_text("")
    output = tmp_path / "acc.txt.gz"
    result = subprocess.run([sys.executable, str(SCRIPT), "--reports", str(batch),
                             "--output", str(output)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    with gzip.open(output, "rt") as handle:
        assert handle.read().split() == ["CM1.1", "CM2.1", "JA3.1", "NC_1.1", "NC_2.1"]


def test_passed_genomes_own_ids_are_added(tmp_path):
    batch = tmp_path / "batch_1"
    batch.mkdir()
    with gzip.open(batch / "GCF_1.1.jsonl.gz", "wt") as out:
        out.write(json.dumps({"genbank_accession": "CM1.1", "refseq_accession": "NC_1.1"}) + "\n")
    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    (genome_dir / "GCF_1.1.fas.gz.fai").write_text("NC_1.1\t5000\t0\t60\t61\n")
    # no report (skipped for its size): its own IDs, incl. the mitochondrion
    (genome_dir / "GCA_9.1.fas.gz.fai").write_text("JAX1.1\t2000\t0\t60\t61\nOX9.1\t16000\t0\t60\t61\n")
    (genome_dir / "GCA_8.1.fas.gz.fai").write_text("FAILED1.1\t10\t0\t60\t61\n")
    genomes = tmp_path / "genomes.tsv"
    genomes.write_text("genome\tsequences_final\tstatus\nGCF_1.1\t1\tPASS\n"
                       "GCA_9.1\t2\tPASS\nGCA_8.1\t0\tFAIL:min_bp\n")
    output = tmp_path / "acc.txt.gz"
    result = subprocess.run([sys.executable, str(SCRIPT), "--reports", str(batch),
                             "--genomes", str(genomes), "--genome-dir", str(genome_dir),
                             "--output", str(output)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    with gzip.open(output, "rt") as handle:
        assert handle.read().split() == ["CM1.1", "JAX1.1", "NC_1.1", "OX9.1"]
