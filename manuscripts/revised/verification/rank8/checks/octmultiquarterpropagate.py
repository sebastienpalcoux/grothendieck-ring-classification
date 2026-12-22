"""Character congruences on the active quarter columns at conductor 120."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiquarterframe
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Multiplicity 1 4384",
    "Multiplicity 3 192",
]


def verify(prefix, src):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"quarterpropagate"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(src)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def records():
    src = octmultiquarterframe.records()
    verify(octmultisplit.projection(), src)
    return src


def run():
    records()
    print("Conductor 120. Dyadic congruence on the 4576 quarter lifts.")


if __name__ == "__main__":
    run()
