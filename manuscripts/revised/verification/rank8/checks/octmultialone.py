"""Exclude the isolated primitive conductor eight at dyadic valuation seven."""
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultilift
import octmultisection

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Alone 3219 2718 24 504120 504120 82344 75152",
]


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisection.records()
    signed = octmultilift.records()
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultialone"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(src), str(signed)], cwd=SOURCE.parent,
                    stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    print("Conductor 120. Excluded the isolated primitive mode of conductor eight.")


if __name__ == "__main__":
    run()
