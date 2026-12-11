"""Publish a validated build as a read-only release for users (step 9).

What users get, in <releases>/<version>/: one self-contained folder per
source (a sub-catalogue that can be used alone or with any others), and one
taxonomy shared by all of them.

  README.md                    what the release is, its sources, how to use them
  taxonomy/                    the NCBI taxdump all taxIDs refer to
                               (nodes.dmp, names.dmp, merged.dmp, delnodes.dmp)
  <source>/
    shards/                    bgzipped FASTA shards + .fai/.gzi indexes (for alignment)
    genomes/                   the same sequences, one file per genome:
                               <accession>.fas.gz + .fai/.gzi
    acc2taxid.gz               sequence -> taxID
    sequences.tsv.gz           every sequence: genome, shard, taxID, organelle
    genomes.tsv                genomes in the catalogue (NCBI genome sources)
    assemblies.tsv.gz          every assembly offered, in or out, and why
    reference.yaml             ready-to-paste entry for the classifier config
  versions.tsv, summary.tsv, validation.tsv, config.used.yaml
  MANIFEST.sha256              checksum of every file above

and <releases>/latest -> <version>.

Safety:
  * refuses "dev", a build with any FAIL check, a build made from uncommitted
    code, and a version that is already published (releases never change)
  * builds the release in a hidden folder and renames it only when complete,
    so users never see a half-written release
  * files are hard-linked from the build when possible (no extra disk space,
    instant), otherwise copied
  * the finished release is made read-only for everyone
"""

import argparse
import csv
import datetime
import hashlib
import os
import shutil
import stat
import sys
from pathlib import Path

TAXDUMP_FILES = ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp", "TAXDUMP_DATE"]
REPORTS = ["versions.tsv", "summary.tsv", "validation.tsv", "config.used.yaml"]
# Per-source tables for users; "required" ones exist for every source type.
TABLES = [("sequences.tsv.gz", True), ("genomes.tsv", False), ("assemblies.tsv.gz", False)]
SHARD_SUFFIX = ".fas.gz"
GENOME_SUFFIXES = (".fas.gz", ".fas.gz.fai", ".fas.gz.gzi")


def fail(message):
    sys.exit(f"publish: {message}")


def read_tsv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def link_or_copy(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def make_read_only(root):
    for dirpath, dirnames, filenames in os.walk(root):
        for name in filenames:
            os.chmod(Path(dirpath) / name, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)
    for dirpath, dirnames, filenames in os.walk(root, topdown=False):
        os.chmod(dirpath, stat.S_IRUSR | stat.S_IXUSR | stat.S_IRGRP | stat.S_IXGRP
                 | stat.S_IROTH | stat.S_IXOTH)


def reference_yaml(name, n_shards, target):
    """Entry for one source in the classifier (aeDNA / ngs-taxon) config."""
    source = target / name
    return (
        f"# {name}: entry for the classifier config (aeDNA / ngs-taxon).\n"
        "# Check the key names against your workflow's config. Paths point into\n"
        "# this release; all sources share the same taxonomy.\n"
        f"{name}:\n"
        f"  n_shards: {n_shards}\n"
        f"  path: {source / 'shards' / (name + '.{n_shard}' + SHARD_SUFFIX)}\n"
        f"  acc2taxid: {source / 'acc2taxid.gz'}\n"
        "  taxonomy:\n"
        f"    nodes: {target / 'taxonomy' / 'nodes.dmp'}\n"
        f"    names: {target / 'taxonomy' / 'names.dmp'}\n"
    )


def readme(version, sources, versions, summary, published):
    values = {r["item"]: r["value"] for r in versions}
    metrics = {(r["source"], r["metric"]): r["value"] for r in summary}
    lines = [
        f"# DNA reference catalogue — release {version}",
        "",
        f"Published: {published}",
        f"Pipeline commit: {values.get('pipeline_commit', 'unknown')}",
        f"NCBI taxonomy snapshot (taxdump): {values.get('taxonomy_date', 'unknown')}",
        "",
        "## Sources",
        "",
        "Each source is a sub-catalogue in its own folder. Align against one source,",
        "several, or all of them: they share one taxonomy, so any combination works.",
        "",
        "| source | type | metadata snapshot | shards | sequences | taxIDs |",
        "|---|---|---|---|---|---|",
    ]
    for name, kind in sources:
        lines.append(
            f"| {name} | {kind} | {values.get(f'metadata_date:{name}', 'n/a')} "
            f"| {metrics.get((name, 'shards'), '?')} | {metrics.get((name, 'sequences'), '?')} "
            f"| {metrics.get((name, 'taxids'), '?')} |"
        )
    lines += [
        "",
        "## Contents",
        "",
        "- `taxonomy/` — the NCBI taxonomy (nodes, names, merged, delnodes) all taxIDs refer to",
        "- `<source>/shards/` — bgzipped FASTA shards with `.fai`/`.gzi` indexes, for alignment",
        "- `<source>/genomes/` — the same sequences, one bgzipped and indexed FASTA per genome",
        "  (`<accession>.fas.gz`), exactly as in the shards (after the sequence filters)",
        "- `<source>/acc2taxid.gz` — sequence accession -> taxID",
        "- `<source>/reference.yaml` — the source's entry for the classifier config"
        " (number of shards, shard path, acc2taxid, taxonomy)",
        "- `<source>/genomes.tsv` — the genomes in the catalogue: accession, organism, taxID,",
        "  lineage, NCBI assembly statistics, and their sequences, organelles and shards here",
        "- `<source>/assemblies.tsv.gz` — every assembly NCBI offered, same columns, with",
        "  `status` (in the catalogue, or why not) and the genome that represents its species",
        "- `<source>/sequences.tsv.gz` — every sequence: genome, shard, length, taxID, organelle",
        "- `versions.tsv` — snapshot dates, pipeline commit and tool versions",
        "- `summary.tsv`, `validation.tsv`, `config.used.yaml` — build numbers, checks and exact settings",
        "- `MANIFEST.sha256` — checksums; verify with `sha256sum -c MANIFEST.sha256`",
        "",
        "Use the taxonomy in this folder together with the acc2taxid files: taxIDs are",
        "merged and deleted between NCBI taxonomy versions, so a different taxdump",
        "can give wrong or missing assignments.",
    ]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True)
    parser.add_argument("--build", required=True, help="<data_dir>/builds/<version>")
    parser.add_argument("--data-dir", required=True, help="where the build's shards are")
    parser.add_argument("--taxdump", required=True)
    parser.add_argument("--sources", required=True, help="comma-separated name:type")
    parser.add_argument("--releases", required=True, help="folder holding all releases")
    parser.add_argument("--record", required=True, help="TSV written into the build")
    args = parser.parse_args()

    version = args.version
    build, data, releases = Path(args.build), Path(args.data_dir), Path(args.releases)
    sources = [tuple(s.split(":", 1)) for s in args.sources.split(",")]
    report_dir = build / "release"

    # --- refuse anything that should not reach users -------------------------
    if version == "dev":
        fail('version "dev" is for testing and is never published; '
             "set catalogue.version to the release name")
    failed = [r for r in read_tsv(report_dir / "validation.tsv") if r["status"] != "PASS"]
    if failed:
        fail("validation has failed checks: " + ", ".join(r["check"] for r in failed))
    versions = read_tsv(report_dir / "versions.tsv")
    dirty = {r["item"]: r["value"] for r in versions}.get("pipeline_uncommitted_changes", "0")
    if dirty != "0":
        fail("the build was made from uncommitted code; commit, rebuild, then publish")
    target = releases / version
    if target.exists():
        fail(f"{target} already exists; a published release is never changed")

    # --- assemble in a hidden folder ------------------------------------------
    releases.mkdir(parents=True, exist_ok=True)
    staging = releases / f".{version}.incomplete"
    if staging.exists():  # left over from an interrupted attempt
        shutil.rmtree(staging)
    staging.mkdir()

    final = releases.resolve() / version  # where users will find it
    for name, _ in sources:
        shard_dir = data / name / "shards"
        shards = sorted(p for p in shard_dir.iterdir() if p.is_file()) if shard_dir.is_dir() else []
        n_shards = sum(p.name.endswith(SHARD_SUFFIX) for p in shards)
        if not n_shards:
            fail(f"no shards found in {shard_dir}")
        for path in shards:
            link_or_copy(path, staging / name / "shards" / path.name)
        # The genomes in the shards: those that passed the stage-2 checks.
        checks = build / "metadata" / f"{name}.sequence_filters.genomes.tsv"
        if not checks.exists():
            fail(f"missing {checks}")
        passed = [r["genome"] for r in read_tsv(checks) if r["status"] == "PASS"]
        for genome in passed:
            for suffix in GENOME_SUFFIXES:
                path = data / name / "genomes" / f"{genome}{suffix}"
                if not path.exists():
                    fail(f"missing {path}")
                link_or_copy(path, staging / name / "genomes" / path.name)
        link_or_copy(build / "taxonomy" / "ncbi" / f"{name}.acc2taxid.gz",
                     staging / name / "acc2taxid.gz")
        for suffix, required in TABLES:
            path = build / "metadata" / f"{name}.{suffix}"
            if path.exists():
                link_or_copy(path, staging / name / suffix)
            elif required:
                fail(f"missing {path}")
        (staging / name / "reference.yaml").write_text(reference_yaml(name, n_shards, final))
    for name in TAXDUMP_FILES:
        link_or_copy(Path(args.taxdump) / name, staging / "taxonomy" / name)
    for name in REPORTS:
        shutil.copy2(report_dir / name, staging / name)

    published = datetime.date.today().isoformat()
    (staging / "README.md").write_text(
        readme(version, sources, versions, read_tsv(report_dir / "summary.tsv"), published))

    files = sorted(p for p in staging.rglob("*") if p.is_file())
    with open(staging / "MANIFEST.sha256", "w") as out:
        for path in files:
            out.write(f"{sha256(path)}  {path.relative_to(staging)}\n")

    # --- make it read-only and visible ----------------------------------------
    make_read_only(staging)
    os.rename(staging, target)
    link = releases / ".latest.tmp"
    if link.is_symlink() or link.exists():
        link.unlink()
    link.symlink_to(version)
    os.replace(link, releases / "latest")

    with open(args.record, "w") as out:
        out.write("item\tvalue\n")
        out.write(f"version\t{version}\n")
        out.write(f"path\t{target.resolve()}\n")
        out.write(f"published\t{published}\n")
        out.write(f"files\t{len(files) + 1}\n")
    print(f"published {target} ({len(files) + 1} files); latest -> {version}")


if __name__ == "__main__":
    main()
