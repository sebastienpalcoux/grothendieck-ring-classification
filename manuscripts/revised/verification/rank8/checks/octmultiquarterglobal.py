"""Global induction ratios modulo pi^6 at denominator eight, conductor 120."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiquarterfour
import octmultiquarterlink
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    'unit classes 32768 with odd projections 32768 reduction at eight 512',
    'q 16 unit subgroup 32768',
    'Pair 1 2 1940',
    'Pair 1 32 2324',
    'Pair 3 2 96',
    'Pair 3 32 96',
    'Regular 0 1193440',
    'Regular 4 477016',
    'Regular 8 4536',
    'Systems 13',
    'Units 0 2304',
    'Units 4 130560',
    'Units 8 559104',
]


def verify(prefix, frame, third):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"quarterglobal"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(frame), str(third)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def records():
    src = octmultiquarterlink.records()
    verify(octmultisplit.projection(), octmultiquarterfour.records(), src)
    return src


def run():
    records()
    print("Conductor 120. The global induction ratios propagate on the four odd quarter columns.")


if __name__ == "__main__":
    run()
