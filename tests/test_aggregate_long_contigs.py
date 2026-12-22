"""The long-contig threshold is applied when the stage-2 reports are collected."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "src" / "sequence_filters" / "aggregate.py"


def make(tmp_path, fractions):
    data = tmp_path / "data"
    (data / "genomes").mkdir(parents=True)
    selected = tmp_path / "selected.tsv"
    selected.write_text("accession\n" + "".join(f"{g}\n" for g in fractions))
    for g, f in fractions.items():
        (data / "genomes" / f"{g}.check.tsv").write_text(
            "genome\tsequences_raw\tbp_raw\tsequences_final\tbp_final\t"
            "long_contig_fraction\tstatus\n"
            f"{g}\t2\t2000\t1\t1500\t{f}\tPASS\n")
        steps = data / "sequence_filters" / g
        steps.mkdir(parents=True)
        (steps / "1.min_length.summary.tsv").write_text(
            "genome\tstep\tfilter\tremoved\tchanged\n" f"{g}\t1\tmin_length\t1\t0\n")
        (steps / "1.min_length.affected.tsv").write_text("header\n")
    return data, selected


def run(tmp_path, data, selected, threshold):
    out = tmp_path / "genomes.tsv"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--selected", str(selected), "--data-dir", str(data),
         "--steps-config", "min_length", "--genomes", str(out),
         "--steps", str(tmp_path / "steps.tsv"), "--affected", str(tmp_path / "aff.tsv.gz"),
         "--log", str(tmp_path / "log.tsv"), "--min-long-contig-fraction", threshold],
        capture_output=True, text=True)
    return result, out


def statuses(out):
    rows = [line.split("\t") for line in out.read_text().splitlines()]
    return {r[0]: r[-1] for r in rows[1:]}


def test_threshold(tmp_path):
    data, selected = make(tmp_path, {"G1": "0.9500", "G2": "0.6000"})
    result, out = run(tmp_path, data, selected, "0.8")
    assert result.returncode == 0, result.stderr
    assert statuses(out) == {"G1": "PASS", "G2": "FAIL:long_contig_fraction"}
    log = dict(l.split("\t") for l in (tmp_path / "log.tsv").read_text().splitlines())
    assert log["genomes_passed"] == "1" and log["genomes_failed_long_contig_fraction"] == "1"


def test_no_threshold_keeps_all(tmp_path):
    data, selected = make(tmp_path, {"G1": "0.9500", "G2": "0.6000"})
    result, out = run(tmp_path, data, selected, "")
    assert result.returncode == 0, result.stderr
    assert set(statuses(out).values()) == {"PASS"}


def test_threshold_needs_a_measurement(tmp_path):
    data, selected = make(tmp_path, {"G1": ""})
    result, _ = run(tmp_path, data, selected, "0.8")
    assert result.returncode != 0 and "no long_contig_fraction" in result.stderr
