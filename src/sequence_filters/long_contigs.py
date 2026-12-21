"""Fraction of a genome's bases that lie in contigs of at least L bp.

Read-level classification can only place a read, or detect a gene, on a
stretch of sequence long enough to hold it. This measures how much of an
assembly is in such stretches:

    fraction = bases in contigs >= min_length / all bases

Bases are A, C, G, T and other non-N letters; N is not counted.
With split_at_n (the default), a contig is a run of sequence between Ns, so
a scaffold of 50 kb made of 2 kb pieces counts as 2 kb pieces. Without it,
each sequence counts whole, as NCBI gives it.

Reads the raw FASTA (plain or gzip) line by line, so memory stays small
even for chromosomes of several Gbp.
"""

import gzip
import re
import subprocess

N_RUNS = re.compile(rb"[Nn]+")


def open_fasta(path):
    """Lines of a FASTA file as bytes; gzip is read through `gzip -dc`, which is faster."""
    if str(path).endswith(".gz"):
        proc = subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE,
                                bufsize=1 << 20)
        try:
            yield from proc.stdout
        finally:
            proc.stdout.close()
            if proc.wait() != 0:
                raise RuntimeError(f"gzip -dc {path} failed")
    else:
        with open(path, "rb") as handle:
            yield from handle


def long_contig_bases(path, min_length, split_at_n=True):
    """(bases in contigs >= min_length, all bases), N not counted."""
    long_bp = total_bp = 0

    if split_at_n:
        run = 0  # length of the current N-free run

        def close(length):
            nonlocal long_bp, total_bp
            total_bp += length
            if length >= min_length:
                long_bp += length

        for line in open_fasta(path):
            if line.startswith(b">"):
                close(run)
                run = 0
                continue
            parts = N_RUNS.split(line.rstrip())
            run += len(parts[0])  # continues the run of the line before
            for part in parts[1:]:  # each N run ends a contig
                close(run)
                run = len(part)
        close(run)
        return long_bp, total_bp

    length = bases = 0  # of the current sequence, with and without N
    for line in open_fasta(path):
        if line.startswith(b">"):
            total_bp += bases
            long_bp += bases if length >= min_length else 0
            length = bases = 0
            continue
        line = line.rstrip()
        length += len(line)
        bases += len(line) - line.count(b"N") - line.count(b"n")
    total_bp += bases
    long_bp += bases if length >= min_length else 0
    return long_bp, total_bp


def long_contig_fraction(path, min_length, split_at_n=True):
    long_bp, total_bp = long_contig_bases(path, min_length, split_at_n)
    return long_bp / total_bp if total_bp else 0.0
