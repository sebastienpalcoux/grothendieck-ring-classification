"""Single labels in the first-level column at eight."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import os
from subprocess import PIPE, run as execute

import octmultisevenpieces
import octmultisplit

from octmultifivepairbound import COND, MODE, SCALE, sign, upper_energy
from octmultieightangle import divided

from octmultisevencontact import stages

PROFILE = {i: (0, 0, 0, 24, 8, 0, 16, 0, r, v, 0, -16, 0, 0, 0, 0, 0)
           for i, (r, v) in enumerate(((-6, 28), (-6, 32), (-10, 32)), 1)}
TARGETS = {(i, k): b for i in PROFILE for k, b in [(2, 400000), (3, -1000000)]}
TARGETS.update({(1, 4): 1620000, (2, 4): 1620000, (3, 5): 600000, (3, 6): -1150000})


def angular(i0, kind, bound, coeffs):
    x, y, c, e, d, h, *r = (Q(t, SCALE) for t in coeffs)
    assert e >= 0 and not d
    if not r:
        r = [0]*7
    total = x+y+h+sum(2*t-t*t for t in r)-e*bound
    phase = 0
    for i, w, row in stages(PROFILE[i0]):
        m = MODE[i]
        u = x-sum(sign(m, g)*t*t for g, t in enumerate(r, 1))
        v = y+sum(2*sign(m, g)*t for g, t in enumerate(r, 1))
        if m == 2:
            phase += 1
        terms = []
        for j, ((p, q, z), contact) in enumerate(row):
            t = divided(u*p+v*q+h*z, COND[i])+c*contact
            if m == 2:
                jj = (1, Q(-1, 3), 0)[j//2]
                sigma = (1, -1, 0, 0)[phase-1]
                targets = (-q, -sigma*jj, sigma*jj,
                           (-Q(6, 5)+Q(36, 25)*sigma)*p - p*p,
                           sigma*p, -sigma*p)
                t += e*targets[kind-1]
            terms.append(t)
        total += w*min(terms)
    return total/8


def proofs():
    pending = set(TARGETS)
    for line in SOURCE.with_suffix(".txt").read_text().splitlines():
        i, k, b, *row = map(int, line.split())
        assert b == TARGETS[i, k]
        pending.remove((i, k))
        assert len(row) in (7, 20)
        assert all(abs(t) <= SCALE * 10**6 for t in row)
        t = Q(row[6], SCALE)
        a = (i, k, Q(b, SCALE))
        assert angular(*a, row[:6]) > t + Q(1, 10**8)
        if len(row) == 7:
            assert not row[5] and not t
            continue
        assert row[5] == SCALE and 0 < t < Q(1, 7)
        h = Q(row[12], SCALE)
        assert angular(*a, row[7:]) > max(upper_energy(z)+h*z
                                            for z in (t, Q(1, 7))) + Q(1, 10**8)
    assert not pending


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Lifts 86 lattices 5 remain 6528",
    "Rows 4480 86 0",
    "Systems 86 0 matches 128052 7652",
]


def verify(prefix, source, dest):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultisevenlastx"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        result = execute([str(exe), str(prefix), str(source), str(dest)],
                         cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert result.stdout.splitlines() == COUNTS, result.stdout
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    proofs()
    data = dest.read_bytes()
    assert len(data) == 6528*14
    ids = {data[j]+256*data[j+1]-1 for j in range(0, len(data), 14)}
    assert len(ids) == 43 and all(0 <= i < len(table) for i in ids)
    assert len({table[i][0] for i in ids}) == 31
    assert len({table[i][20:] for i in ids}) == 27


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/"lastx7.bin"
    verify(octmultisplit.projection(), octmultisevenpieces.records(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultiquarterthird
    import octmultipairtransport
    assert totals(octmultisplit.projection(), records(),
                  octmultiquarterthird.records(), octmultipairtransport.records()) == (19298, 144, 63, 61)
    print("Conductor 120. Single labels in the first-level column at eight exclude 86 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
