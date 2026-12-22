"""A high phase, compression at three and the conductor-eight contact test."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import os
from subprocess import PIPE, run as execute

import octmultisevenlow
import octmultisplit

from octmultifivepairbound import COND, MODE, SCALE, sign, upper_energy
from octmultieightangle import divided

from octmultisevencontact import stages

PROFILES = {
    68: (0, 0, 0, 24, 0, 0, 24, 0, -6, 28, 0, -16, 0, 8, 0, 0, 0),
    72: (0, 0, 0, 24, 0, 0, 24, 0, -6, 32, 0, -16, 0, 16, 0, 0, 0),
}
TARGETS = {(68, 1): 13000000, (68, 2): 14500000, (72, 1): 11550000, (72, 3): -6600000}


def angular(profile, kind, bound, coeffs):
    x, y, c, e, h, *r = (Q(t, SCALE) for t in coeffs)
    assert e >= 0
    if not r:
        r = [0]*7
    total = x+y+h+sum(2*t-t*t for t in r)-e*bound
    for i, w, row in stages(profile):
        m = MODE[i]
        u = x-sum(sign(m, g)*t*t for g, t in enumerate(r, 1))
        v = y+sum(2*sign(m, g)*t for g, t in enumerate(r, 1))
        terms = []
        for j, ((p, q, z), contact) in enumerate(row):
            extra = 0
            if (kind == 1 and m == 2) or (kind == 2 and m == 7):
                extra = -q
            if kind == 3 and m == 2:
                extra = (-1, Q(1, 3), 0)[j//2]
            terms.append(divided(u*p+v*q+h*z, COND[i])+c*contact+e*extra)
        total += w*min(terms)
    return total/8


def proofs():
    pending = set(TARGETS)
    for line in SOURCE.with_suffix(".txt").read_text().splitlines():
        n, k, b, *row = map(int, line.split())
        assert b == TARGETS[n, k]
        pending.remove((n, k))
        assert len(row) == 18 and row[4] == SCALE
        assert all(abs(t) <= SCALE * 10**6 for t in row)
        t = Q(row[5], SCALE)
        assert 0 < t < Q(1, 7)
        a = (PROFILES[n], k, Q(b, SCALE))
        assert angular(*a, row[:5]) > t + Q(1, 10**8)
        h = Q(row[10], SCALE)
        assert angular(*a, row[6:]) > max(upper_energy(z)+h*z
                                             for z in (t, Q(1, 7))) + Q(1, 10**8)
    assert not pending


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Lifts 68 72 lattices 3 remain 6806",
    "Systems 72 0 matches 10470 4318",
]


def verify(prefix, source, dest):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultisevenhigh"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        result = execute([str(exe), str(prefix), str(source), str(dest)],
                         cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert result.stdout.splitlines() == COUNTS, result.stdout
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    proofs()
    data = dest.read_bytes()
    assert len(data) == 6806*14
    ids = {data[j]+256*data[j+1]-1 for j in range(0, len(data), 14)}
    assert len(ids) == 52 and all(0 <= i < len(table) for i in ids)
    assert len({table[i][0] for i in ids}) == 35
    assert len({table[i][20:] for i in ids}) == 32


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/"high7.bin"
    verify(octmultisplit.projection(), octmultisevenlow.records(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultiquarterthird
    import octmultipairtransport
    assert totals(octmultisplit.projection(), records(),
                  octmultiquarterthird.records(), octmultipairtransport.records()) == (19576, 153, 66, 66)
    print("Conductor 120. A high phase and contact exclude 140 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
