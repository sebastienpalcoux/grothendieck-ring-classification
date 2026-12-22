"""Blockwise mass and residues at three for the pair (2,7)."""
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairtrace as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "Induction 64",
    "Four 4 3,1,64 3,2,64 4,4,64 4,7,64",
    "Four 8 3,1,64 3,2,64 4,4,64 4,7,64",
    "Induction 64",
    "Four 4 3,1,64 3,2,64 4,4,64 4,7,64",
    "Four 8 3,1,64 3,2,64 4,4,64 4,7,64",
]


def run():
    if not __debug__:
        raise SystemExit("Assertions required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    with TemporaryDirectory() as d:
        exe = Path(d)/"contact"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O2",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), *map(str, sources)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    print("Conductor 120. Two classes on groups of four at three.")


if __name__ == "__main__":
    run()
