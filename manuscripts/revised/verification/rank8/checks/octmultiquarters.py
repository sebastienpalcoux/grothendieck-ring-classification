"""Equal quarter masses at eight and sixty, q=32."""
from fractions import Fraction as Q
from pathlib import Path
import os
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import octmultiquarter
from functools import lru_cache
from octmultifivepairbound import lower_root, ROOT


def bounds():
    def hi(d):
        return (lower_root(d)+Q(1,ROOT))/d

    def minimum(c,d):
        return min(j*d + h*j*c*(hi(8) if h*j*c<0 else lower_root(8)/8)
                   for j in (-Q(1,3),1) for h in (-Q(1,5),1))

    x,y,b = 7,Q(3,2),Q(1,4)
    total = (x+y-(x+2*y)*(hi(12)/2+3*hi(60)/8)
             -(Q(x,2)+y)*hi(5)-x*(hi(24)+hi(120)+hi(40))
             +minimum(x,-b)/2+minimum(-x,-b)/4+minimum(-2*y,3*b)/4)
    assert total>Q(27,1000)


SOURCE = Path(__file__).resolve().with_suffix(".cc")


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Equal 22856 18464 4152 6',
        'Special 240 9',
        'Left 36872 213 73 41',
    ], output


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    bounds()
    src = octmultiquarter.records()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / SOURCE.stem
    dst = Path(folder.name) / "signed.txt"
    execute([os.environ.get("CXX","c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    check(p.stdout)
    with dst.open() as data:
        assert sum(1 for line in data)==36872
    return folder, dst


def records():
    return _data()[1]


def run():
    records()
    print("Conductor 120. Two quarter masses at eight and sixty leave at most 240 lifts.")


if __name__ == "__main__":
    run()
