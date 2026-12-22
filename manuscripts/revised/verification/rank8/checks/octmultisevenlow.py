"""The two low phases, compression at three and the conductor-eight contact test."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import os
from subprocess import PIPE, run as execute

import octmultisevenpeak
import octmultisplit

from octmultifivepairbound import COND, MODE, SCALE, lists, sign, upper_energy
from octmultieightangle import divided

PROFILE = (0, 0, 0, 24, 0, 0, 8, 0, -6, 24, 0, -16, 8, 0, 0, 0, 0)
LOWER = (30000000, 60000000, 0, -4242641, 13416408, 5477226, SCALE)
UPPER = (223559339, 589296488, -15007687, -39154221, 120907680,
         52399753, 90119264, 2827045, 10332160, 11020646, 7327960,
         6664987, 14817956, 19659400)


def rays():
    z = tuple(Q(v, 32) for v in PROFILE)
    p = [(1+z[9])/2]
    for i in (12, 13, 3, 5, 4, 6):
        p.extend([1-z[i], z[i]])
    p.extend([z[11], z[9], z[10], z[8]])
    for i, w, row in lists(p):
        assert w >= 0
        if MODE[i] in (2, 4):
            yield i, w, [(v, 1 if k < 2 else -Q(1, 3)) for k, v in enumerate(row[:4])]
        elif MODE[i] == 6:
            yield i, w, [(v, 1) for v in row[:2]]
        else:
            yield i, w, [(v, 0) for v in row]


def angular(coeffs):
    x, y, a, b, c, e, h, *r = (Q(t, SCALE) for t in coeffs)
    assert e >= 0
    if not r:
        r = [0]*7
    total = x+y+h+sum(2*t-t*t for t in r)-a*Q(4, 3)-(b+c)*Q(7, 9)-e/3
    for i, w, row in rays():
        m = MODE[i]
        u = x-sum(sign(m, g)*t*t for g, t in enumerate(r, 1))
        v = y+sum(2*sign(m, g)*t for g, t in enumerate(r, 1))
        total += w*min(divided(u*p+v*q+h*z, COND[i])
                       + (b*j-a*q if m == 2 else c*j if m == 4 else -e*q if m == 7 else 0)
                       for (p, q, z), j in row)
    return total/8


def proofs():
    t = Q(1191714, SCALE)
    assert angular(LOWER) > t + Q(1, 10**8)
    assert angular(UPPER) > max(upper_energy(z)+Q(UPPER[6], SCALE)*z
                                for z in (t, Q(1, 7))) + Q(1, 10**8)


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Lifts 480 lattices 2 remain 6946",
    "Systems 480 0 matches 0 0",
]


def verify(prefix, source, dest):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultisevenlow"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        result = execute([str(exe), str(prefix), str(source), str(dest)],
                         cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert result.stdout.splitlines() == COUNTS, result.stdout
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    proofs()
    data = dest.read_bytes()
    assert len(data) == 6946*14
    ids = {data[j]+256*data[j+1]-1 for j in range(0, len(data), 14)}
    assert len(ids) == 57 and all(0 <= i < len(table) for i in ids)
    assert len({table[i][0] for i in ids}) == 37
    assert len({table[i][20:] for i in ids}) == 33


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/"low7.bin"
    verify(octmultisplit.projection(), octmultisevenpeak.records(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultiquarterthird
    import octmultipairtransport
    assert totals(octmultisplit.projection(), records(),
                  octmultiquarterthird.records(), octmultipairtransport.records()) == (19716, 158, 67, 67)
    print("Conductor 120. Two low phases and contact exclude 480 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
