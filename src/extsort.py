"""Sorting more lines than fit in memory, with GNU sort on disk.

The eukaryote catalogue can hold hundreds of millions of sequences
(625 million in a test build without the contig N50 limit), so the
pipeline steps that handle every sequence of a source sort on disk
instead of in memory. Byte order (LC_ALL=C), which is also Python's
order for ASCII strings.
"""

import os
import subprocess


class ExternalSort:
    """Write lines in, then read them back sorted.

        with ExternalSort(tmpdir, ["-t", "\\t", "-k1,1"]) as s:
            for x in things:
                s.write(f"{key}\\t{value}\\n")
            for line in s.sorted():
                ...
    """

    def __init__(self, tmpdir, options=(), memory="4G", threads=4):
        os.makedirs(tmpdir, exist_ok=True)
        self.proc = subprocess.Popen(
            ["sort", *options, "-S", memory, f"--parallel={threads}", "-T", str(tmpdir)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1 << 20,
            env=dict(os.environ, LC_ALL="C"))
        self.write = self.proc.stdin.write

    def sorted(self):
        """All lines written, in sorted order (call once, after writing)."""
        self.proc.stdin.close()
        yield from self.proc.stdout
        if self.proc.wait() != 0:
            raise RuntimeError("sort failed")

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        if self.proc.poll() is None:
            self.proc.kill()
            self.proc.wait()
        return False


def sorted_file(path, tmpdir, options=(), memory="4G", threads=4):
    """Sort a file on disk into another file; returns the new path."""
    out = f"{path}.sorted"
    subprocess.run(["sort", *options, "-S", memory, f"--parallel={threads}",
                    "-T", str(tmpdir), "-o", out, str(path)],
                   check=True, env=dict(os.environ, LC_ALL="C"))
    return out
