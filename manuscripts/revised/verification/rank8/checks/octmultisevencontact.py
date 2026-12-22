"""Contact in the conductor-eight mode at valuation seven."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import os
from subprocess import PIPE, run as execute

import octmultifourmodes
import octmultisplit
from octmultifivepairbound import COND, EPS, MODE, SCALE, lists, sign, upper_energy
from octmultieightangle import divided


def stages(z):
    z = tuple(Q(v, 32) for v in z)
    assert not any(z[:3]) and z[3] and not all(z[3:7])
    loss, r, v, x, y = z[7:12]
    t = (1 + v - loss) / 2
    profile = [t]
    for i in (12, 13, 3, 5, 4, 6):
        profile.extend([1-z[i], z[i]])
    profile.extend([y, 2*t - 1, x, r])
    data = list(lists(profile))
    i, mass, rays = data[-1]
    assert COND[i] == 5 and mass == 1-t
    data[-1] = i, t-v, rays
    phases = 0
    for i, mass, rays in data:
        assert mass >= 0
        if COND[i] == 8:
            h = 1 if phases < 2 else -1
            weights = [j*(h-1+2*z[3]) for j in (1, Q(-1, 3), 0) for _ in range(2)]
            phases += 1
        else:
            weights = [0]*len(rays)
        assert len(rays) == len(weights)
        yield i, mass, list(zip(rays, weights))
    assert phases == 4


def low(data, x, y, w, h, rates=(0,)*7):
    total = x + y + h + sum(2*v-v*v for v in rates)
    for i, mass, rays in data:
        a = x - sum(t*t*sign(MODE[i], g) for g, t in enumerate(rates, 1))
        b = y + sum(2*t*sign(MODE[i], g) for g, t in enumerate(rates, 1))
        total += mass*min(divided(a*p+b*u+h*r, COND[i])+w*f
                          for (p, u, r), f in rays)
    return total/8


def check(row):
    z = row[:17]
    data = list(stages(z))
    n = row[21]
    assert n >= 0 and len(row) == 22+12*n
    assert all(abs(v) < (10**6)*SCALE for v in row)
    x, y, w, lo = (Q(v, SCALE) for v in row[17:21])
    assert low(data, x, y, w, 1) > lo+EPS
    if n == 0:
        assert lo > Q(1, 7)
    for k in range(n):
        i = 22+12*k
        hi, x, y, w, h, *rates = (Q(v, SCALE) for v in row[i:i+12])
        if k+1 == n:
            hi = Q(1, 7)
        assert 0 < lo < hi <= Q(1, 7)
        assert low(data, x, y, w, h, rates) > max(
            upper_energy(v)+h*v for v in (lo, hi)) + EPS
        lo = hi
    return z


def proofs():
    return {check(tuple(map(int, line.split())))
            for line in Path(__file__).with_suffix('.txt').read_text().splitlines()}


SOURCE = Path(__file__).resolve().with_suffix(".cc")
CERT = SOURCE.with_suffix(".txt")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Required 2304 13152 24114",
    "Systems 57 34058 864",
    "Groups 9521446 7020894 140768",
    "Matches 2065428 268344",
]


def verify(prefix, source, dest):
    if not __debug__:
        raise SystemExit("Assertions are required")
    assert len(proofs()) == 123
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultisevencontact"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        result = execute([str(exe), str(prefix), str(source), str(CERT), str(dest)],
                         cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert result.stdout.splitlines() == COUNTS, result.stdout
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    data = dest.read_bytes()
    assert len(data) == 18750*14
    ids = {data[j]+256*data[j+1]-1 for j in range(0, len(data), 14)}
    assert len(ids) == 292 and all(0 <= i < len(table) for i in ids)
    assert len({table[i][0] for i in ids}) == 59
    assert len({table[i][20:] for i in ids}) == 50


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/"contact7.bin"
    verify(octmultisplit.projection(), octmultifourmodes.other(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultipairpeak
    import octmultiphaseangle
    n = totals(octmultisplit.projection(), records(), octmultifourmodes.records(),
               octmultipairpeak.records(), octmultiphaseangle.records())
    assert n == (49398, 740, 197, 120)
    print("Conductor 120. Contact at three excludes 39570 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
