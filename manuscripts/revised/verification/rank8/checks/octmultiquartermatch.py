"""Matching the three groups at conductor 120."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiquarterfour
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    'unit classes 32768 with odd projections 32768 reduction at eight 512',
    'q 16 unit subgroup 32768',
    'Shape 8 0 0 4 420 3362688',
    'Shape 8 0 4 4 3284 7364832',
    'Shape 8 0 4 8 3424 1017824',
    'Shape 8 0 8 8 1912 46648',
    'Shape 4 0 0 4 420 1713600',
    'Shape 4 0 4 4 420 148224',
    'Shape 4 0 8 4 180 23040',
    'Denominator four 3424 16 8'
]


def checkmask(data):
    assert len(data) == 4576 and max(data) < 128
    assert sum(bool(v) for v in data) == 3424
    for k, line in enumerate(COUNTS[2:-1]):
        assert sum(1 for v in data if v & (1 << k)) == int(line.split()[-2])
    return data


def verify(prefix, src):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"quartermatch"
        dest = Path(folder)/"match.mask"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(src), str(dest)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
        return checkmask(dest.read_bytes())


@lru_cache(maxsize=1)
def records():
    src = octmultiquarterfour.records()
    return src, verify(octmultisplit.projection(), src)


def run():
    records()
    print("Conductor 120. At most 3424 denominator-four lifts remain.")


if __name__ == "__main__":
    run()
