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
import tempfile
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

    with tempfile.TemporaryDirectory() as tmp:
        zip_path = Path(tmp) / f"{accession}.zip"
        subprocess.run(command + ["--filename", str(zip_path)], check=True)

        with zipfile.ZipFile(zip_path) as archive:
            # The genome FASTA only; never cds_from_genomic or rna_from_genomic.
            fasta = [name for name in archive.namelist()
                     if name.endswith("_genomic.fna") and "_from_genomic" not in name]
            if len(fasta) != 1:
                sys.exit(f"{accession}: expected 1 genome FASTA in the download, found {len(fasta)}")
                
            # compresslevel=1: level 9 (Python's default) runs at ~2 MB/s on DNA
            # and took hours per large genome. This file is temporary.
            with archive.open(fasta[0]) as src, gzip.open(output, "wb", compresslevel=1) as dst:
                if src.peek(1)[:1] != b">":
                    sys.exit(f"{accession}: downloaded file is not FASTA")
                shutil.copyfileobj(src, dst)

    print(f"{accession}: saved {output}")


if __name__ == "__main__":
    main()