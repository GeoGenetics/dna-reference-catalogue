"""Batches of genomes: the unit of work of stage 1 downloads and stage 2 filters.

A full build has >100,000 genomes. One Snakemake job per genome and step
(hundreds of thousands of jobs) made Snakemake itself the bottleneck: each
scheduling round went through every job and took ~10 s. So genomes are
processed in batches: one job downloads, or filters, a whole batch.

The genomes of a source are the `accession` column of its selected.tsv, in
file order; batch b (1-based) holds genomes (b-1)*size ... b*size-1. The
Snakefile and the batch scripts both use this module, so they always agree.
"""

import csv


def read_genomes(selected):
    """The genomes of a source, in the order of its selected.tsv."""
    with open(selected) as handle:
        return [row["accession"] for row in csv.DictReader(handle, delimiter="\t")]


def n_batches(n_genomes, size):
    return (n_genomes + size - 1) // size


def batch_slice(genomes, batch, size):
    """The genomes of batch number `batch` (1-based)."""
    if batch < 1 or size < 1:
        raise ValueError(f"bad batch {batch} or size {size}")
    return genomes[(batch - 1) * size: batch * size]
