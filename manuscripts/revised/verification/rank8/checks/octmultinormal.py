"""Check the normal basis at valuation seven and conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
from functools import lru_cache


def witness():
    from fractions import Fraction
    from math import gcd
    d = (1,3,2,6,5,15,10,30)

    def times(x, y):
        w = [0]*8
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                w[i^j] += a*b*gcd(d[i],d[j])
        return tuple(w)

    h = Fraction(1,2)
    factors = [(0,0,0,0,-1), (h,0,0,0,-h), (1,0,1)]
    factors += [(5,0,0,-2)]*2 + [(h,0,0,0,h)]*7
    factors += [(4,0,0,0,0,-1)]*3 + [(-3,0,0,0,0,0,1)]*3
    v = (1,)
    for f in factors:
        v = times(v,f)
    assert v == (5040,-2745,0,-45,2212,-1250,-28,-35)
    n = (1,)
    for g in range(4):
        n = times(n, tuple((-1)**bin(i&g).count("1")*a
                           for i,a in enumerate(v[4:])))
    assert n == (-258701730524,0,0,0,0,0,0,0)
    assert n[0] % 8 == 4 and n[0] % 17 == 11
    assert 11 not in {i*i % 17 for i in range(17)}


def check(output):
    witness()
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Orders 6484 2985',
        'Binary label 1 residues 2432 orbits 304 lifts 4 2 0 0 0',
        'Witness 2 6 0 0 1 80638 7 40317 80637 0',
        'Witness 2 6 0 40320 1 80638 7 40317 40317 40320',
        'Binary label 2 residues 2176 orbits 272 lifts 8 4 4 2 2',
        'Binary label 6 residues 2560 orbits 320 lifts 0 0 0 0 0',
        'Binary label 7 residues 2816 orbits 352 lifts 8 4 4 2 0',
        'Binary label 4 residues 992 orbits 124 lifts 0 0 0 0 0',
        'Binary label 5 residues 576 orbits 72 lifts 0 0 0 0 0',
        'Binary label 3 residues 896 orbits 112 lifts 0 0 0 0 0',
    ]


@lru_cache(maxsize=1)
def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    source = Path(__file__).resolve().with_suffix(".cc")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultinormal"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(source), "-o", str(exe)], check=True)
        result = execute([str(exe)], cwd=source.parent, text=True,
                         stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print("Conductor 120, valuation seven. The vacuum conjugates form a normal basis.")


if __name__ == "__main__":
    run()
