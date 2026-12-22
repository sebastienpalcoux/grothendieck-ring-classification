"""The remaining lifts with the nonintegral column and companion seven."""
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultihalfrow
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "Products 2 18 0",
]


def verify(projections, records):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultihalfclose"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


def run():
    verify(octmultisplit.projection(), octmultihalfrow.records())
    print("Conductor 120. The remaining 18 lifts with companion seven are excluded.")


if __name__ == "__main__":
    run()
