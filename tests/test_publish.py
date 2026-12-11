"""Publishing a release (src/release/publish.py, step 9)."""

import stat
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "src" / "release" / "publish.py"


def make_build(tmp_path, status="PASS", dirty="0"):
    """A minimal finished build: one source, two shards, taxonomy, reports."""
    build = tmp_path / "catalogue" / "2027-06"
    data = tmp_path / "store" / "work" / "2027-06"
    shards = data / "src1" / "shards"
    shards.mkdir(parents=True)
    for n in (1, 2):
        for suffix in (".fas.gz", ".fas.gz.fai", ".fas.gz.gzi", ".stats.tsv"):
            (shards / f"src1.{n}{suffix}").write_text(f"shard {n}{suffix}\n")
    genomes = data / "src1" / "genomes"
    genomes.mkdir(parents=True)
    for genome in ("GCA_1.1", "GCA_2.1", "GCA_3.1"):  # GCA_3.1 failed stage 2
        for suffix in (".fas.gz", ".fas.gz.fai", ".fas.gz.gzi", ".check.tsv"):
            (genomes / f"{genome}{suffix}").write_text(genome + suffix + "\n")
    taxdump = build / "taxonomy" / "ncbi" / "taxdump"
    taxdump.mkdir(parents=True)
    for name in ("nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"):
        (taxdump / name).write_text(name + "\n")
    (taxdump / "TAXDUMP_DATE").write_text("2027-06-01\n")
    (build / "taxonomy" / "ncbi" / "src1.acc2taxid.gz").write_text("acc\n")
    (build / "metadata").mkdir()
    for suffix in ("sequences.tsv.gz", "genomes.tsv", "assemblies.tsv.gz"):
        (build / "metadata" / f"src1.{suffix}").write_text(suffix + "\n")
    (build / "metadata" / "src1.sequence_filters.genomes.tsv").write_text(
        "genome\tstatus\nGCA_1.1\tPASS\nGCA_2.1\tPASS\nGCA_3.1\tFAIL:min_bp\n")
    reports = build / "release"
    reports.mkdir()
    (reports / "validation.tsv").write_text(
        f"check\tsource\tstatus\tdetail\nunique_ids\tall\t{status}\tx\n")
    (reports / "versions.tsv").write_text(
        "item\tvalue\npipeline_commit\tabc1234\n"
        f"pipeline_uncommitted_changes\t{dirty}\ntaxonomy_date\t2027-06-01\n"
        "metadata_date:src1\t2027-06-01\n")
    (reports / "summary.tsv").write_text(
        "source\tstep\tmetric\tvalue\nsrc1\t6 shards\tshards\t2\n"
        "src1\t7 sequences\tsequences\t10\nsrc1\t7 sequences\ttaxids\t3\n")
    (reports / "config.used.yaml").write_text("catalogue: {}\n")
    return build, data, taxdump


def publish(tmp_path, build, data, taxdump, version="2027-06"):
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--version", version, "--build", str(build),
         "--data-dir", str(data), "--taxdump", str(taxdump),
         "--sources", "src1:ncbi_genomes", "--releases", str(tmp_path / "store" / "releases"),
         "--record", str(build / "release" / "published.tsv")],
        capture_output=True, text=True)


def test_publishes_complete_read_only_release(tmp_path):
    build, data, taxdump = make_build(tmp_path)
    result = publish(tmp_path, build, data, taxdump)
    assert result.returncode == 0, result.stderr

    releases = tmp_path / "store" / "releases"
    release = releases / "2027-06"
    assert (releases / "latest").resolve() == release.resolve()
    source = release / "src1"
    assert sorted(p.name for p in (source / "shards").iterdir()) == sorted(
        f"src1.{n}{s}" for n in (1, 2) for s in (".fas.gz", ".fas.gz.fai", ".fas.gz.gzi", ".stats.tsv"))
    assert sorted(p.name for p in source.iterdir()) == [
        "acc2taxid.gz", "assemblies.tsv.gz", "genomes", "genomes.tsv", "reference.yaml",
        "sequences.tsv.gz", "shards"]
    # Only the genomes in the shards (passed stage 2), with their indexes.
    assert sorted(p.name for p in (source / "genomes").iterdir()) == sorted(
        f"{g}{s}" for g in ("GCA_1.1", "GCA_2.1") for s in (".fas.gz", ".fas.gz.fai", ".fas.gz.gzi"))
    assert (release / "taxonomy" / "nodes.dmp").exists()
    assert (release / "taxonomy" / "TAXDUMP_DATE").exists()

    reference = (source / "reference.yaml").read_text()
    assert "n_shards: 2\n" in reference
    assert f"path: {release.resolve()}/src1/shards/src1.{{n_shard}}.fas.gz" in reference
    assert f"nodes: {release.resolve()}/taxonomy/nodes.dmp" in reference
    assert "2027-06-01" in (release / "README.md").read_text()

    manifest = (release / "MANIFEST.sha256").read_text().splitlines()
    listed = {line.split("  ", 1)[1] for line in manifest}
    on_disk = {str(p.relative_to(release)) for p in release.rglob("*")
               if p.is_file() and p.name != "MANIFEST.sha256"}
    assert listed == on_disk

    writable = stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH
    assert not any(p.stat().st_mode & writable for p in release.rglob("*"))
    assert not release.stat().st_mode & writable
    assert not list(releases.glob(".*incomplete"))


@pytest.mark.parametrize("kwargs, version, message", [
    ({}, "dev", "dev"),
    ({"status": "FAIL"}, "2027-06", "failed checks"),
    ({"dirty": "2"}, "2027-06", "uncommitted"),
])
def test_refuses_unfit_builds(tmp_path, kwargs, version, message):
    build, data, taxdump = make_build(tmp_path, **kwargs)
    result = publish(tmp_path, build, data, taxdump, version=version)
    assert result.returncode != 0
    assert message in result.stderr
    assert not (tmp_path / "store" / "releases" / version).exists()


def test_never_overwrites_a_release(tmp_path):
    build, data, taxdump = make_build(tmp_path)
    assert publish(tmp_path, build, data, taxdump).returncode == 0
    again = publish(tmp_path, build, data, taxdump)
    assert again.returncode != 0
    assert "already exists" in again.stderr
