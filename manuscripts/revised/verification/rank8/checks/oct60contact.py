"""Signed supports of the last dyadic involution in conductor 60."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

from oct60base import mul, phi, r, Y, units, signature, roots
import oct60energy


def signs():
    intervals = list(roots())
    t = (-5,) + tuple(2*a for a in phi[1:])
    sig = signature(t, intervals)
    restored = []
    for i in range(256):
        a = (1,)
        for j, v in enumerate(units+(Y,)):
            if i >> j & 1:
                a = mul(a, v)
        b = (1,)
        for _ in range(40):
            b = tuple(z % 3 for z in mul(b, a, (-1, 0, 1, 0, 1)))
        if b == (2, 0, 0, 0) and signature(mul(a, r), intervals) in (sig, 255 ^ sig):
            restored.append((i & 127) + 128 + 2*(i & 128))
    assert restored == [391, 510]


def check(transcript):
    assert transcript.splitlines()[-2:] == ['Contact 746 33 45774',
                                           'Miss 256 16 24 1524 39']


@lru_cache(maxsize=1)
def verify():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    signs()
    data = oct60energy.inputs()
    src = Path(__file__).resolve().with_name("oct60miss.cc")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"oct60miss"
        execute([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], input=data, text=True, stdout=PIPE, check=True)
    check(result.stdout)


def run():
    verify()
    print("Conductor 60, class 1791. Separation at three in 746 of the 786 tuples with two real active modes.")


if __name__ == "__main__":
    run()
