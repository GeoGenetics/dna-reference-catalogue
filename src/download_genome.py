"""Download one genome assembly from NCBI and save it as gzipped FASTA.

Usage: python3 src/download_genome.py ACCESSION OUTPUT.fna.gz

Uses NCBI Datasets (`datasets download genome accession`). The API key
is taken from the NCBI_API_KEY environment variable, if it is set.
"""

import gzip
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    accession, output = sys.argv[1], Path(sys.argv[2])

    command = ["datasets", "download", "genome", "accession", accession,
               "--include", "genome"]
    if os.environ.get("NCBI_API_KEY"):
        command += ["--api-key", os.environ["NCBI_API_KEY"]]

    # Work next to the output (project storage), not in the node's /tmp,
    # which may be too small for the zip of a large genome.
    output.parent.mkdir(parents=True, exist_ok=True)
    partial = output.with_name(output.name + ".partial")
    # Fixed name per genome: a retry first clears what a killed attempt left.
    workdir = output.parent / f".{accession}.download"
    shutil.rmtree(workdir, ignore_errors=True)
    partial.unlink(missing_ok=True)
    workdir.mkdir()
    try:
        zip_path = workdir / f"{accession}.zip"
        subprocess.run(command + ["--filename", str(zip_path)], check=True)

        with zipfile.ZipFile(zip_path) as archive:
            # The genome FASTA only; never cds_from_genomic or rna_from_genomic.
            fasta = [name for name in archive.namelist()
                     if name.endswith("_genomic.fna") and "_from_genomic" not in name]
            if len(fasta) != 1:
                sys.exit(f"{accession}: expected 1 genome FASTA in the download, found {len(fasta)}")

            # compresslevel=1: level 9 (Python's default) runs at ~2 MB/s on DNA
            # and took hours per large genome. This file is temporary.
            # Written under a temporary name and renamed only when complete, so
            # an interrupted download can never be mistaken for a finished one.
            try:
                with archive.open(fasta[0]) as src, gzip.open(partial, "wb", compresslevel=1) as dst:
                    if src.peek(1)[:1] != b">":
                        sys.exit(f"{accession}: downloaded file is not FASTA")
                    shutil.copyfileobj(src, dst)
            except BaseException:
                partial.unlink(missing_ok=True)
                raise
            os.replace(partial, output)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)

    print(f"{accession}: saved {output}")


if __name__ == "__main__":
    main()