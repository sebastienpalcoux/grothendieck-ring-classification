"""Unit classes and residue lines for the final four lists."""
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairglobal
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "Test 2 4 3 8 40 12",
    "Test 2 8 3 8 26 8",
    "Test 3 4 3 8 40 12",
    "Test 3 8 3 8 26 8",
]


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), octmultipairglobal.records())
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"codes"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), *map(str, sources)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    print("Conductor 120. The final support of signature four misses induction at three and five.")


if __name__ == "__main__":
    run()
