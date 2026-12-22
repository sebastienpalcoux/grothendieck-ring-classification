"""Eliminate the last local order of class 1670 at conductor sixty."""
from fractions import Fraction as F
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

from oct60base import root_bounds, zero, tiny
from oct60gram import inputs
from oct60half import lower

source = Path(__file__).resolve()


def energy():
    lines = iter(source.with_suffix(".txt").read_text().splitlines())

    def read(n):
        row = tuple(map(F, next(lines).split()))
        assert len(row) == n
        return row

    def test(A=zero, B=zero, t=0):
        return lower(k, read(3), A, B, t)

    records = {}
    for _ in range(35):
        key = tuple(map(int, next(lines).split()))
        assert len(key)==12 and key not in records
        k = tuple(F(x, 64) for x in key)
        l, = read(1)
        assert 0 < l < F(1, 7) and test(t=1) > l + tiny
        m, M = read(7), read(7)
        for j in range(7):
            assert m[j] < M[j]
            e = tuple(F(int(i==j)) for i in range(7))
            assert test([-m[j]*a for a in e], e)>0
            assert test([M[j]*a for a in e], [-a for a in e])>0
        upper = -test([a*b for a, b in zip(m, M)], [-a-b for a, b in zip(m, M)])
        assert upper < 2
        assert 8-(root_bounds(6*(1-l))[1]-root_bounds(l)[0])**2 > F(7, 2) + tiny
        hdr = tuple(map(F, next(lines).split()))
        count = int(hdr[0])
        assert count in (0, 1, 2) and len(hdr)==max(1, count)
        records[key] = int(count==0)
        if count==0:
            continue
        for r in hdr[1:] + (F(1, 7),):
            t, *a = read(8)
            assert 0 < t < 100 and l < r <= F(1, 7)
            value = test([-v*v for v in a], [2*v for v in a], t)
            for u in (l, r):
                bound = 7-30*u-12*root_bounds(u*(1-6*u))[0]+t*u
                assert value > bound + F(1, 100000)
            l = r
    assert not list(lines) and len(records)==35 and sum(records.values())==13
    return "".join(" ".join(map(str, key+(bit,)))+"\n" for key, bit in records.items())


def run():
    if not __debug__:
        raise SystemExit("Use Python without -O or PYTHONOPTIMIZE")
    data = inputs() + energy()
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "oct60quint"
        execute([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                 str(source.with_suffix(".cc")), "-o", str(exe)], check=True)
        out = execute([str(exe)], input=data, text=True, stdout=PIPE, check=True)
    assert out.stdout.split() == ["969", "181", "35", "13", "0"]
    print("Conductor 60. Energy and exact phase costs exclude class 1670.")


if __name__ == "__main__":
    run()
