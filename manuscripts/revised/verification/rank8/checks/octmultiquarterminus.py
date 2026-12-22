"""Negative indicators and signature one at the four quarter masses."""
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiquarterframe
import octmultiquarterthird
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Negative rows 3928 336",
    "First rows 280 65520",
]


def verify(prefix, frame, third):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "quarterminus"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(frame), str(third)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


def run():
    verify(octmultisplit.projection(), octmultiquarterframe.records(),
           octmultiquarterthird.records())
    print("Conductor 120. No group at valuation zero has signature one.")


if __name__ == "__main__":
    run()
