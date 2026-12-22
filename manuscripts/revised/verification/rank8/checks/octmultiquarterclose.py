"""The unique group of eight at conductor 120."""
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
    "One 3928 868016 73872 97152 0 0",
    "One 336 90960 5088 14784 0 0",
]


def verify(prefix, frame, third):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "quarterclose"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(frame), str(third)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


def run():
    verify(octmultisplit.projection(), octmultiquarterframe.records(),
           octmultiquarterthird.records())
    from octmultibranches import totals
    import octmultipairtrace
    assert totals(octmultisplit.projection(), octmultipairtrace.records()) == (672, 10, 5, 5)
    print("Conductor 120. One group of eight cannot occur.")


if __name__ == "__main__":
    run()
