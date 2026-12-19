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
