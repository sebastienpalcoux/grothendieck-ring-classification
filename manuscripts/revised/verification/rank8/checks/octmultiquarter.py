"""Unequal primitive masses at eight and sixty, q=32."""
from fractions import Fraction as Q
from pathlib import Path
import os
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import octmultiextra
from functools import lru_cache
from octmultifivepairbound import lower_root, ROOT


def bounds():
    # Replace each reciprocal square root by an upper bound.
    def hi(d):
        return (lower_root(d)+Q(1,ROOT))/d
    for b,c in ((4,6),(6,0),(2,8)):
        l = (2-(1+Q(b,16))*hi(12)-(Q(3,4)+Q(c,16))*hi(60)
             -Q(3,2)*hi(8)-hi(40)-hi(24)-hi(120)-hi(5))
        assert l-Q(1,2**500)>Q(62,1000)
    assert 6*Q(62,1000)>max(Q(12,5)*hi(60),2*hi(120))
    assert 3*Q(62,1000)**2 > Q(6,5)*Q(1,240)+Q(1,1600)


SOURCE = Path(__file__).resolve().with_suffix(".cc")


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Quarter 18096 1868 1232 13832',
        'Signatures 312 920 5',
        'Real 880 40 2 1',
        'Left 59488 327 126 52',
    ], output


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    bounds()
    src = octmultiextra.records()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / SOURCE.stem
    dst = Path(folder.name) / "signed.txt"
    execute([os.environ.get("CXX","c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    check(p.stdout)
    with dst.open() as data:
        assert sum(1 for line in data)==59488
    return folder, dst


def records():
    return _data()[1]


def run():
    records()
    print("Conductor 120. At most 40 lifts at primitive masses 3/4 at eight and 1/4 at sixty.")


if __name__ == "__main__":
    run()
