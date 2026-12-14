"""Unpack a FASTA archive (tar.gz, possibly split into parts) into the cache.

For sources of type "fasta_archive", e.g. PhyloNorway: one FASTA file per
sample (or genome) inside a tar.gz, delivered split into parts. In ONE pass
over the archive:

  * the parts are read in order, as one stream, and its MD5 is computed;
    the run fails if it differs from the expected MD5;
  * every FASTA file becomes <outdir>/genomes/<genome>.fna.gz (gzip level 1),
    <genome> being the file name without its FASTA suffixes;
  * every sequence's ID (first word of the header) and length are recorded.

Outputs (written only when everything is complete and the MD5 matches):
  <outdir>/genomes/<genome>.fna.gz
  --index     TSV.gz: genome, sequence_id, length
  --manifest  TSV: genome, file, sequences, bp
  --date      the newest file date in the archive (YYYY-MM-DD): the snapshot date
"""

import argparse
import datetime
import gzip
import hashlib
import os
import re
import shutil
import sys
import tarfile
from pathlib import Path

SUFFIXES = re.compile(r"(\.renamed)?\.(fasta|fas|fa|fna)(\.gz)?$", re.IGNORECASE)


class PartsReader:
    """Read a list of files as one stream, computing its MD5."""

    def __init__(self, paths):
        self.paths = list(paths)
        self.md5 = hashlib.md5()
        self.handle = None

    def read(self, size=-1):
        while True:
            if self.handle is None:
                if not self.paths:
                    return b""
                self.handle = open(self.paths.pop(0), "rb")
            data = self.handle.read(size if size and size > 0 else 1 << 24)
            if data:
                self.md5.update(data)
                return data
            self.handle.close()
            self.handle = None

    def drain(self):
        """Read to the end (tar may stop before the last bytes): the full MD5."""
        while self.read(1 << 24):
            pass
        return self.md5.hexdigest()


def genome_name(member_name):
    base = os.path.basename(member_name)
    name = SUFFIXES.sub("", base)
    if name == base:
        return None  # not a FASTA file
    return name


def copy_fasta(src, dst_path, genome, index):
    """Copy one FASTA member to gzip; write genome, sequence ID, length to index."""
    sequences = bp = 0
    seq_id, length = None, 0
    with gzip.open(dst_path, "wb", compresslevel=1) as dst:
        while True:
            line = src.readline()
            if not line:
                break
            dst.write(line)
            if line.startswith(b">"):
                if seq_id is not None:
                    index.write(f"{genome}\t{seq_id}\t{length}\n")
                    sequences += 1
                    bp += length
                words = line[1:].split()
                if not words:
                    raise ValueError(f"{genome}: empty FASTA header")
                seq_id, length = words[0].decode(), 0
            else:
                if seq_id is None and line.strip():
                    raise ValueError(f"{genome}: sequence before the first header")
                length += len(line.strip())
    if seq_id is not None:
        index.write(f"{genome}\t{seq_id}\t{length}\n")
        sequences += 1
        bp += length
    return sequences, bp


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parts", nargs="+", required=True,
                        help="the archive's parts, in order (or the archive itself)")
    parser.add_argument("--md5", required=True, help="expected MD5 of the whole archive")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--index", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--date", required=True)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    genomes_dir = outdir / "genomes"
    # A rerun starts clean: nothing of an interrupted run is reused.
    shutil.rmtree(genomes_dir, ignore_errors=True)
    genomes_dir.mkdir(parents=True)

    reader = PartsReader(sorted(args.parts))
    manifest, newest = [], 0
    index_partial = f"{args.index}.partial"
    with gzip.open(index_partial, "wt", compresslevel=1) as index:
        index.write("genome\tsequence_id\tlength\n")
        with tarfile.open(fileobj=reader, mode="r|gz") as archive:
            for member in archive:
                if not member.isfile():
                    continue
                genome = genome_name(member.name)
                if genome is None:
                    print(f"skipped (not FASTA): {member.name}", flush=True)
                    continue
                path = genomes_dir / f"{genome}.fna.gz"
                if path.exists():
                    sys.exit(f"two FASTA files for {genome} in the archive")
                n, bp = copy_fasta(archive.extractfile(member), path, genome, index)
                manifest.append((genome, path.name, n, bp))
                newest = max(newest, member.mtime)
                print(f"{genome}\t{n} sequences\t{bp} bp", flush=True)

    md5 = reader.drain()
    if md5 != args.md5:
        os.remove(index_partial)
        shutil.rmtree(genomes_dir, ignore_errors=True)
        sys.exit(f"MD5 mismatch: archive {md5}, expected {args.md5}: parts missing or changed")
    if not manifest:
        sys.exit("no FASTA files in the archive")

    os.replace(index_partial, args.index)
    with open(f"{args.manifest}.partial", "w") as out:
        out.write("genome\tfile\tsequences\tbp\n")
        for row in manifest:
            out.write("\t".join(map(str, row)) + "\n")
    with open(args.date, "w") as out:
        out.write(datetime.date.fromtimestamp(newest).isoformat() + "\n")
    os.replace(f"{args.manifest}.partial", args.manifest)  # last: the unpack is complete
    print(f"{len(manifest)} FASTA files, {sum(r[2] for r in manifest)} sequences, "
          f"MD5 {md5} OK", flush=True)


if __name__ == "__main__":
    main()
