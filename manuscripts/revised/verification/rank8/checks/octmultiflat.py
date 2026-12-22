"""Congruences modulo four on the second support."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultidisjointangle as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Checks 7 20 0 0 548 260",
    "Uniform 11920 123 19 30",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst = path/"disjoint", path/"disjoint.bin"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    raw, cuts, old = prior.records().read_bytes(), dst.read_bytes(), prior.supports().read_bytes()
    assert len(raw) == 14*len(old) == 14*12468 and len(cuts) == 14*11920
    keep = set(cuts[i:i+14] for i in range(0, len(cuts), 14))
    which = [j for j in range(len(old)) if raw[14*j:14*j+14] in keep]
    assert b"".join(raw[14*j:14*j+14] for j in which) == cuts
    flag = path/"signs.bin"
    flag.write_bytes(bytes(old[j] for j in which))
    return folder, dst, flag


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    import octmultisevenrows
    import octmultipairmixed
    import octmultiintegralpair
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultisevenrows.records(),
                  octmultipairmixed.records(), records(),
                  octmultiintegralpair.records()) == (148990, 1830, 281, 192)
    print("Conductor 120. Uniformity modulo four leaves at most 11920 lifts for the disjoint pair.")


if __name__ == "__main__":
    run()
