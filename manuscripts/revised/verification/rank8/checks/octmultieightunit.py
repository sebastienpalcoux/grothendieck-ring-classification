"""Regular unit orbits on two modes, with checks of the real bounds."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


def certificates():
    import octmultiregular
    octmultiregular.certificates()

    def lo(d):
        return Q(isqrt(10**12 // d), 10**6)

    def hi(d):
        return lo(d) + Q(1, 10**6)

    a = (2 - hi(12) - hi(60) - Q(5, 6)*hi(8) - hi(40) - hi(24)
         - Q(3, 2)*hi(120) - Q(9, 8)*hi(5))
    assert a - Q(1, 2**500) > Q(285, 1000)
    x = Q(7, 50)
    b = (x*(1 - hi(12) - hi(60)/2 - hi(40) - hi(24)
            - hi(120)/2 - Q(3, 8)*hi(5))
         + Q(3, 8)*lo(5)*(1 - hi(60) - hi(8) - hi(120))
         - Q(3, 40) - x*x/4)
    assert b > Q(15, 10000)


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Regular 187 83965',
        'Signed 8831 46 2315 972',
    ], output


def verify():
    import os
    from subprocess import run as execute, PIPE
    from tempfile import TemporaryDirectory
    import octmultisparse
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    source = Path(__file__).resolve().with_suffix('.cc')
    path = octmultisparse.records(2)
    with TemporaryDirectory() as d:
        exe = Path(d)/source.stem
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(source), "-o", str(exe)], check=True)
        result = execute([str(exe), str(path)], cwd=source.parent,
                         text=True, stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print("Conductor 120. Excluded regular orbits of units at all three pairs involving eight.")


if __name__ == '__main__':
    run()
