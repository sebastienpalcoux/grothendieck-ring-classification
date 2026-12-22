"""The final profiles with a primitive mass at sixty."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import os
from subprocess import PIPE, run as execute

import octmultisevenforty
import octmultisplit
from octmultifivepairbound import COND, MODE, SCALE, sign, lists, upper_energy
from octmultieightangle import divided

PROFILE = {1: (0, 0, 16, 16, 0, 0, 16, 0, -14, 32, 0, -16, 8, 0),
           2: (0, 4, 4, 16, 8, 0, 0, 4, -14, 28, 4, -16, 0, 20)}
TARGETS = {(1, 1): 8500000, (1, 2): 2950000, (1, 3): 36800000,
           (2, 1): 9800000, (2, 4): 94200000}


def stages(i0):
    z = tuple(Q(v, 32) for v in PROFILE[i0])
    loss, r, v, x, y = z[7:12]
    t = (1 + v - loss) / 2
    profile = [t]
    for i in (12, 13, 3, 5, 4, 6):
        profile.extend([1-z[i], z[i]])
    profile.extend([y, 2*t - 1, x, r])
    data = list(lists(profile))
    i, mass, row = data[-1]
    assert COND[i] == 5 and mass == 1-t
    data[-1] = i, t-v, row
    debt = z[2]
    for i, w, rays in data:
        if COND[i] == 60 and debt:
            w -= debt
            debt = 0
        assert w >= 0
        yield i, w, rays
    assert not debt


def angular(i0, kind, bound, coeffs):
    x, y, c, h, *r = (Q(t, SCALE) for t in coeffs)
    assert c >= 0
    if not r:
        r = [0]*7
    total = x+y+h+sum(2*t-t*t for t in r)-c*bound
    phase = 0
    for i, w, row in stages(i0):
        m = MODE[i]
        u = x-sum(sign(m, g)*t*t for g, t in enumerate(r, 1))
        v = y+sum(2*sign(m, g)*t for g, t in enumerate(r, 1))
        if m == 2:
            phase += 1
        terms = []
        for j, (p, q, z) in enumerate(row):
            t = divided(u*p+v*q+h*z, COND[i])
            if m == 2:
                jj = (1, Q(-1, 3), 0)[j//2]
                sigma = (1, -1, 0, 0)[phase-1]
                delta = 1 if phase <= 2 else -1
                targets = (-q, -p, (2-4*(delta+sigma))*jj,
                           (6-6*delta-12*sigma)*jj)
                t += c*targets[kind-1]
            terms.append(t)
        total += w*min(terms)
    assert phase == 4
    return total/8


def proofs():
    pending = set(TARGETS)
    for line in SOURCE.with_suffix(".txt").read_text().splitlines():
        i, k, b, *row = map(int, line.split())
        assert b == TARGETS[i, k]
        pending.remove((i, k))
        assert len(row) in (5, 16)
        assert all(abs(t) <= SCALE * 10**6 for t in row)
        t = Q(row[4], SCALE)
        a = (i, k, Q(b, SCALE))
        assert angular(*a, row[:4]) > t + Q(1, 10**8)
        if len(row) == 5:
            assert not row[3] and not t
            continue
        assert row[3] == SCALE and 0 < t < Q(1, 7)
        h = Q(row[8], SCALE)
        assert angular(*a, row[5:]) > max(upper_energy(z)+h*z
                                            for z in (t, Q(1, 7))) + Q(1, 10**8)
    assert not pending


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Loss 3060 lattices 25 remain 3456",
    "Groups 553776 442848 88428",
    "Matches 111816 40680 972",
    "Final 1692 144",
]


def verify(prefix, source, dest):
    if not __debug__:
        raise SystemExit("Assertions are required")
    proofs()
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultisevenloss"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        result = execute([str(exe), str(prefix), str(source), str(dest)],
                         cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert result.stdout.splitlines() == COUNTS, result.stdout
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    data = dest.read_bytes()
    assert len(data) == 3456*14
    ids = {data[j]+256*data[j+1]-1 for j in range(0, len(data), 14)}
    assert len(ids) == 8 and all(0 <= i < len(table) for i in ids)
    assert len({table[i][0] for i in ids}) == 2
    assert len({table[i][20:] for i in ids}) == 2


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/"loss7.bin"
    verify(octmultisplit.projection(), octmultisevenforty.records(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultiquarterthird
    import octmultipairfive
    assert totals(octmultisplit.projection(), records(),
                  octmultiquarterthird.records(), octmultipairfive.records()) == (10498, 71, 22, 25)
    print("Conductor 120. Three half masses exclude 3060 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
