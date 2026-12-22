"""Local rows on the last pair (2,3)."""
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairhigh
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Residues 78030 78030 67980 630 31376",
    "Rows 67980 41952 7236 18792 1471648",
]


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), octmultipairhigh.records(),
               octmultipairhigh.supports())
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"residue"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), *map(str,sources)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    print("Conductor 120. Local rows at the nonintegral pair (2,3).")


if __name__ == "__main__":
    run()
