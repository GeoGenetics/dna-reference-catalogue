"""Organelle labelling in src/annotation/sequence_table.py (step 7)."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "annotation"))

from sequence_table import classify_organelle  # noqa: E402


def test_ncbi_label_is_used():
    assert classify_organelle("mitochondrion", "chr MT") == ("mitochondrion", "ncbi")
    assert classify_organelle("plastid", "anything") == ("plastid", "ncbi")


def test_ncbi_nuclear_is_not_overridden_by_header():
    header = "Homo sapiens chromosome 1 mitochondrial-like region"
    assert classify_organelle("nuclear", header) == ("", "")


def test_ncbi_plasmid_is_not_an_organelle():
    header = "Some fungus mitochondrial plasmid pX, complete sequence"
    assert classify_organelle("plasmid", header) == ("", "")


def test_header_used_only_when_ncbi_has_no_label():
    assert classify_organelle("unknown", "X mitochondrion, complete genome") == ("mitochondrion", "header")
    assert classify_organelle("unknown", "Y chloroplast, complete genome") == ("plastid", "header")
    assert classify_organelle("unknown", "Z apicoplast genome") == ("plastid", "header")
    assert classify_organelle("unknown", "scaffold_12") == ("", "")


def test_molecule_from_report():
    from sequence_table import molecule_from_report
    assert molecule_from_report("Chromosome") == "nuclear"
    assert molecule_from_report("Linkage Group") == "nuclear"   # chromosome from genetic mapping
    assert molecule_from_report("Mitochondrion") == "mitochondrion"
    assert molecule_from_report("Chloroplast") == "plastid"
    assert molecule_from_report("Plasmid") == "plasmid"
    # Prokaryotes: chromosomes are not "nuclear"
    assert molecule_from_report("Chromosome", "chromosome") == "chromosome"
    assert molecule_from_report("Plasmid", "chromosome") == "plasmid"
    # Viruses: their sequences are the genome (or its segments)
    assert molecule_from_report("Chromosome", "genome") == "genome"
