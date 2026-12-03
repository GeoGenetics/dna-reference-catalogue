"""One-off: how are the filter fields stored across all records?"""
import gzip
import json
import sys
from collections import Counter

# Field name -> path inside each JSON record.
FIELDS = {
    "assembly_status": ("assembly_info", "assembly_status"),
    "assembly_level": ("assembly_info", "assembly_level"),
    "refseq_category": ("assembly_info", "refseq_category"),
    "genome_notes": ("assembly_info", "genome_notes"),
    "biosample_owner": ("assembly_info", "biosample", "owner", "name"),
    "contig_n50": ("assembly_stats", "contig_n50"),
    "genome_coverage": ("assembly_stats", "genome_coverage"),
    "number_of_contigs": ("assembly_stats", "number_of_contigs"),
    "total_sequence_length": ("assembly_stats", "total_sequence_length"),
    "total_ungapped_length": ("assembly_stats", "total_ungapped_length"),
    "organism_name": ("organism", "organism_name"),
    "tax_id": ("organism", "tax_id"),
    "source_database": ("source_database",),
}

# Fields where we want a count of every distinct value.
COUNT_VALUES = ["assembly_status", "assembly_level", "refseq_category", "source_database"]


def get(record, path):
    """Follow a path of keys into nested dicts; None if any key is missing."""
    for key in path:
        if not isinstance(record, dict) or key not in record:
            return None
        record = record[key]
    return record


present = Counter()
types = {name: Counter() for name in FIELDS}
examples = {name: [] for name in FIELDS}
values = {name: Counter() for name in COUNT_VALUES}
notes = Counter()
iridian = 0
hybrids = 0
total = 0

with gzip.open(sys.argv[1], "rt") as handle:
    for line in handle:
        record = json.loads(line)
        total += 1

        for name, path in FIELDS.items():
            value = get(record, path)
            if value is None:
                continue
            present[name] += 1
            types[name][type(value).__name__] += 1
            if len(examples[name]) < 3 and value not in examples[name]:
                examples[name].append(value)

        for name in COUNT_VALUES:
            values[name][get(record, FIELDS[name])] += 1
        for note in get(record, FIELDS["genome_notes"]) or []:
            notes[note] += 1
        if get(record, FIELDS["biosample_owner"]) == "Iridian Genomes":
            iridian += 1
        if " x " in (get(record, FIELDS["organism_name"]) or ""):
            hybrids += 1

print(f"records: {total}\n")
print(f"{'field':24} {'present':>8} {'%':>6}  types / examples")
for name in FIELDS:
    pct = 100 * present[name] / total
    print(f"{name:24} {present[name]:8} {pct:6.1f}  {dict(types[name])}  {examples[name]}")

for name in COUNT_VALUES:
    print(f"\n{name}:")
    for value, n in values[name].most_common():
        print(f"  {n:7}  {value}")

print("\ngenome_notes (all values):")
for note, n in notes.most_common():
    print(f"  {n:7}  {note}")

print(f"\nIridian Genomes assemblies: {iridian}")
print(f"Hybrid names (' x '):       {hybrids}")