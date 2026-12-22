"""Excluding integral supports on the last profile of (2,3)."""
from fractions import Fraction as Q
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairhigh
import octmultisplit
from octmultipairbudget import lower, lists, bound, upper_energy
from octmultipairtwoshift import check, SCALE, EPS

SOURCE = Path(__file__).resolve().with_suffix(".cc")
PROFILE = (256,192,64,192,64,128,128,256,0,128,128,256,0,0,256,0,-112)


def angles():
    data = [list(map(int, line.split())) for line in
            SOURCE.with_suffix(".txt").read_text().splitlines()]
    assert len(data)==4
    rows = list(lists(tuple(Q(t, 256) for t in PROFILE)))
    for i in range(2):
        assert check(data[i]) == (PROFILE, 4+i, 0)
        a,b,lo,x,y,h,u,*tail = [Q(v, SCALE) for v in data[i+2]]
        assert Q(1,10) < lo < Q(1,7) and len(tail)==8
        assert bound(rows, (), [()], a, b, 1) > lo + EPS
        k = tail[-1]
        assert k>=0 and u==0
        l,t = (0,Q(7,15)) if i==0 else (Q(57,100)*k,1)
        z = lower(rows, x,y,h,k,l,tail[:7])-k*t/8
        assert z > max(upper_energy(v)+h*v for v in (lo, Q(1,7)))+EPS


COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 2048 131072 43008 0",
    "Lifts 108 2 2",
    "Options 4212 12 12 512",
]


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    angles()
    sources = (octmultisplit.projection(), octmultipairhigh.records(),
               octmultipairhigh.supports())
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"weak"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), *map(str,sources)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    print("Conductor 120. Only the nonintegral option remains at (2,3).")


if __name__ == "__main__":
    run()
