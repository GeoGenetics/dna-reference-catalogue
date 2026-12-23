"""Build the per-sequence tables of one source (step 7).

For every sequence in the source's shards:
  * its genome, shard, length, taxID and species taxID
  * its molecule: where NCBI's sequence report places it
      nuclear | chromosome | genome | mitochondrion | plastid | other NCBI value | unknown
    ("nuclear" for eukaryotes, "chromosome" for prokaryotes, which have no
    nucleus, "genome" for viruses; "unknown" = no sequence report, e.g. a
    non-NCBI source)
  * whether it is an organelle, and how we know:
      ncbi   = labelled in NCBI's sequence report
      header = no NCBI label for the sequence (molecule "unknown"), but the
               FASTA header mentions it
    NCBI's label always wins: a sequence NCBI places on a chromosome, plasmid
    etc. is never made an organelle from its header text.
  * its full original header (shards keep only the ID)

Outputs
  --sequences   TSV.gz: one row per sequence (all of the above)
  --acc2taxid   TSV.gz: accession, accession.version, taxid (as in v3)
  --organelles  TSV: the mitochondrial and plastid sequences only
  --log         TSV: counts
"""

import argparse
import csv
import gzip
import json
import os
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from extsort import ExternalSort  # noqa: E402

# NCBI "assigned_molecule_location_type" -> our molecule label
PLASTIDS = {"chloroplast", "plastid", "apicoplast", "chromatophore",
            "cyanelle", "leucoplast", "proplastid", "chromoplast"}
HEADER_MITO = re.compile(r"mitochondri", re.IGNORECASE)
HEADER_PLASTID = re.compile(r"chloroplast|plastid|apicoplast", re.IGNORECASE)


def molecule_from_report(location_type, chromosome_label="nuclear"):
    value = location_type.lower()
    if value in ("chromosome", "linkage group"):
        return chromosome_label   # incl. unplaced/unlocalized scaffolds; a linkage
                                  # group is a chromosome found by genetic mapping
    if value in ("mitochondrion", "kinetoplast"):
        return "mitochondrion"
    if value in PLASTIDS:
        return "plastid"
    return value                  # e.g. "plasmid": kept as NCBI says


def classify_organelle(molecule, header):
    """(organelle, evidence) of one sequence.

    NCBI's molecule label is used whenever there is one. The header is only
    searched when NCBI has no label (molecule "unknown"), e.g. sequences
    missing from the report or sources without sequence reports.
    """
    if molecule in ("mitochondrion", "plastid"):
        return molecule, "ncbi"
    if molecule != "unknown":
        return "", ""
    if HEADER_MITO.search(header):
        return "mitochondrion", "header"
    if HEADER_PLASTID.search(header):
        return "plastid", "header"
    return "", ""


def read_report(path, chromosome_label="nuclear"):
    """sequence accession -> (molecule, role), from an NCBI sequence report."""
    info = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if not line.strip():
                continue
            r = json.loads(line)
            value = (molecule_from_report(r.get("assigned_molecule_location_type", ""),
                                          chromosome_label),
                     r.get("role", ""))
            for key in ("genbank_accession", "refseq_accession"):
                if r.get(key):
                    info[r[key]] = value
    return info


def read_headers(path):
    """sequence ID -> rest of the header line."""
    headers = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            seq_id, _, description = line.rstrip("\n").partition(" ")
            headers[seq_id] = description
    return headers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True, help="shard plan (TSV.gz)")
    parser.add_argument("--selected", required=True, help="genomes of the source (TSV)")
    parser.add_argument("--genome-dir", required=True, help="data/<source>/genomes")
    parser.add_argument("--report-dir", default="", help="NCBI sequence reports, if any")
    parser.add_argument("--chromosome-label", default="nuclear",
                        help='molecule label for chromosomes: "nuclear" (eukaryotes) '
                             'or "chromosome" (prokaryotes)')
    parser.add_argument("--sequence-taxids", default="",
                        help="TSV.gz accession, taxid, species_taxid: a taxID per "
                             "sequence (sources whose sequences are not genomes)")
    parser.add_argument("--sequences", required=True)
    parser.add_argument("--acc2taxid", required=True)
    parser.add_argument("--organelles", required=True)
    parser.add_argument("--log", required=True)
    args = parser.parse_args()

    with open(args.selected) as handle:
        genomes = {r["accession"]: r for r in csv.DictReader(handle, delimiter="\t")}

    sequence_taxids = {}
    if args.sequence_taxids:
        with gzip.open(args.sequence_taxids, "rt") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                sequence_taxids[r["accession"]] = (r["taxid"], r["species_taxid"])

    # NCBI reports are fetched in batches: <report-dir>/batch_<n>/<accession>.jsonl.gz
    report_files = {}
    if args.report_dir:
        for path in Path(args.report_dir).glob("**/*.jsonl.gz"):
            report_files[path.name[:-len(".jsonl.gz")]] = path

    columns = ["sequence_id", "genome", "shard", "length", "taxid", "species_taxid",
               "molecule", "role", "organelle", "organelle_evidence", "header"]
    counts = Counter()
    taxids = set()
    n_rows = 0
    current, report, headers = None, {}, {}
    previous = ("", "")
    tmpdir = f"{args.acc2taxid}.tmp"

    # Streams the plan (sorted by genome, then sequence; plan_shards.py writes
    # it so): one genome's headers and report in memory at a time, and the
    # acc2taxid sorted on disk. A source can have hundreds of millions of
    # sequences.
    with gzip.open(args.plan, "rt") as plan, \
            gzip.open(f"{args.sequences}.partial", "wt", compresslevel=1) as out, \
            open(f"{args.organelles}.partial", "w") as organelles, \
            ExternalSort(tmpdir, ["-t", "\t", "-k1,1"]) as acc2taxid:
        out.write("\t".join(columns) + "\n")
        organelles.write("\t".join(columns) + "\n")
        header_row = next(plan).rstrip("\n").split("\t")
        i_id, i_genome, i_length, i_shard = (header_row.index(c) for c in
                                             ("sequence_id", "genome", "length", "shard"))
        for line in plan:
            p = line.rstrip("\n").split("\t")
            genome, seq_id = p[i_genome], p[i_id]
            if (genome, seq_id) < previous:
                raise SystemExit("the shard plan is not sorted by genome and sequence; "
                                 "make it again with plan_shards.py")
            previous = (genome, seq_id)
            if genome != current:  # load this genome's report and headers once
                current = genome
                headers = read_headers(Path(args.genome_dir) / f"{genome}.headers.tsv.gz")
                report = (read_report(report_files[genome], args.chromosome_label)
                          if genome in report_files else {})
                if args.report_dir and genome not in report_files:
                    counts["genomes_without_ncbi_report"] += 1

            if seq_id not in headers:
                raise SystemExit(f"{seq_id}: no header found in {genome}")
            header = headers[seq_id]
            molecule, role = report.get(seq_id, ("unknown", ""))
            organelle, evidence = classify_organelle(molecule, header)

            g = genomes[genome]
            taxid, species = sequence_taxids.get(seq_id, (g["tax_id"], g["species_taxid"]))
            if not taxid:
                raise SystemExit(f"{seq_id}: no taxID")
            row = "\t".join(map(str, [seq_id, genome, p[i_shard], p[i_length], taxid, species,
                                      molecule, role, organelle, evidence, header])) + "\n"
            out.write(row)
            if organelle:
                organelles.write(row)
                counts[f"organelle_{organelle}_{evidence}"] += 1
            acc2taxid.write(f"{seq_id}\t{taxid}\n")
            taxids.add(taxid)
            n_rows += 1
            counts[f"molecule_{molecule}"] += 1

        with gzip.open(f"{args.acc2taxid}.partial", "wt", compresslevel=1) as a2t:
            a2t.write("accession\taccession.version\ttaxid\n")
            for line in acc2taxid.sorted():
                seq_id, taxid = line.rstrip("\n").split("\t")
                a2t.write(f"{seq_id.split('.')[0]}\t{seq_id}\t{taxid}\n")
    for path in (args.sequences, args.organelles, args.acc2taxid):
        os.replace(f"{path}.partial", path)
    try:
        os.rmdir(tmpdir)
    except OSError:
        pass

    with open(args.log, "w") as out:
        out.write("metric\tvalue\n")
        out.write(f"sequences\t{n_rows}\n")
        out.write(f"taxids\t{len(taxids)}\n")
        for key, value in sorted(counts.items()):
            out.write(f"{key}\t{value}\n")

if __name__ == "__main__":
    main()
