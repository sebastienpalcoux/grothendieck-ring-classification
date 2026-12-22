"""The common lists for the half-integral support at (2,7), Y120=0."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairtrace
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Class 0 72 40 90 72 144 65",
    "Class 1 108 42 90 78 162 77",
    "Shared lists 63",
]


@lru_cache(maxsize=1)
def shapes():
    if not __debug__:
        raise SystemExit("Assertions required")
    inputs = octmultisplit.projection(), octmultipairtrace.records()
    with TemporaryDirectory() as name:
        path = Path(name)
        exe, dst = path/"check", path/"lists.txt"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), *map(str, inputs), str(dst)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
        assert dst.read_bytes() == SOURCE.with_suffix(".txt").read_bytes()
        data = tuple(tuple(map(int, r.split())) for r in dst.read_text().splitlines())
        assert len(data) == len(set(data)) == 63
        return data


def run():
    assert len(shapes()) == 63
    print("Conductor 120. All 180 lifts have the same 63 lists.")


if __name__ == "__main__":
    run()
