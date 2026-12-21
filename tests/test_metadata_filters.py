"""Stage-1 metadata filters for NCBI assemblies (src/metadata_filters/ncbi.py)."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "metadata_filters"))

from ncbi import build_filters, taxonomy_filter  # noqa: E402


def assembly(**checkm):
    record = {
        "accession": "GCA_000000001.1",
        "organism": {"organism_name": "Escherichia coli", "tax_id": 562},
        "assembly_info": {"assembly_status": "current"},
        "assembly_stats": {"total_sequence_length": "5000000",
                           "total_ungapped_length": "4990000", "contig_n50": 1000},
    }
    if checkm:
        record["checkm_info"] = checkm
    return record


def first_failure(cfg, record):
    for name, test in build_filters(cfg):
        if not test(record):
            return name
    return "PASS"


def test_only_configured_filters_are_used():
    assert [n for n, _ in build_filters({"assembly_status": "current"})] == ["assembly_status"]
    assert [n for n, _ in build_filters({"min_checkm_completeness": 90,
                                         "max_checkm_contamination": 5})] == [
        "checkm_completeness", "checkm_contamination"]
    # No filters configured: everything passes.
    assert first_failure({}, assembly()) == "PASS"


def test_checkm_thresholds():
    cfg = {"assembly_status": "current", "min_checkm_completeness": 90,
           "max_checkm_contamination": 5}
    assert first_failure(cfg, assembly(completeness=99.1, contamination=0.4)) == "PASS"
    assert first_failure(cfg, assembly(completeness=90, contamination=5)) == "PASS"
    assert first_failure(cfg, assembly(completeness=89.9, contamination=0.4)) == "checkm_completeness"
    assert first_failure(cfg, assembly(completeness=99.1, contamination=5.1)) == "checkm_contamination"


def test_missing_checkm_fails():
    cfg = {"min_checkm_completeness": 90, "max_checkm_contamination": 5}
    assert first_failure(cfg, assembly()) == "checkm_completeness"


def test_eukaryote_filters_unchanged():
    # A low N50 fails the v3 filter; the CheckM filters are not configured here.
    cfg = {"assembly_status": "current", "min_contig_n50": 45110, "max_gap_ratio": 1.1}
    assert first_failure(cfg, assembly()) == "contig_n50"


def test_unknown_setting_is_an_error():
    with pytest.raises(SystemExit, match="min_checkm_complete"):
        build_filters({"min_checkm_complete": 90})


def test_taxid_must_be_in_taxonomy(tmp_path):
    # Taxonomy snapshot knows 562 and the merged (old) taxID 999 -> 562.
    (tmp_path / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n562\t|\t1\t|\tspecies\t|\n")
    (tmp_path / "merged.dmp").write_text("999\t|\t562\t|\n")
    name, test = taxonomy_filter(tmp_path)
    assert name == "taxid_in_taxonomy"
    record = assembly()
    assert test(record)                          # 562: known
    record["organism"]["tax_id"] = 999
    assert test(record)                          # merged: known
    record["organism"]["tax_id"] = 3684163
    assert not test(record)                      # newer than the snapshot


def test_assembly_levels():
    cfg = {"assembly_levels": ["Complete Genome"]}
    record = assembly()
    record["assembly_info"]["assembly_level"] = "Complete Genome"
    assert first_failure(cfg, record) == "PASS"
    record["assembly_info"]["assembly_level"] = "Contig"
    assert first_failure(cfg, record) == "assembly_level"


def test_null_setting_switches_a_filter_off():
    # A build's config file can turn off a filter that config.yaml sets.
    cfg = {"assembly_status": "current", "min_contig_n50": None,
           "max_number_of_contigs": None, "max_gap_ratio": 1.1}
    assert [n for n, _ in build_filters(cfg)] == ["assembly_status", "gap_ratio"]
    assert first_failure(cfg, assembly()) == "PASS"
