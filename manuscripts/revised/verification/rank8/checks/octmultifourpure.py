"""A primitive twist in the four-mode branch at conductor 120."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultifourparity
import octmultisplit
from octmultifivepairbound import (COND, EPS, MODE, ROOT, SCALE, bound, lists,
                                   lower_root, sign, upper_energy)

RAD = (1, 3, 5, 15)
PARAM = ((404, 966, 629, 203), (450, 4000, 360, 190))
DUAL = (15000000, 7500000, 1250497, 143213207, 211119005, 71898456,
        167619420, 5652915, 14100425, 6711817, 10960663, 8700993,
        16695455, 9556667)
SPECIAL = (0, 0, 0, 16, 16, 8, 8, 0, -2, 28, -16, -16, 0, 8)


def units():
    for t in PARAM:
        l, *a = (Q(x, 1000) for x in t)
        assert l >= Q(1, 3) and l + a[0]/(4*l) >= 1
        assert l + a[1]/(16*l) >= Q(1, 2)
        assert sum(1/(d*x) for d, x in zip(RAD[1:], a)) < Q(999, 1000)**2
    for p in product(range(-7, 8), range(-9, 10), range(-4, 5)):
        if p[2] == 0 and abs(p[0])+abs(p[1]) <= 1:
            continue
        x = [1, 0, 0, 0]
        for i, (n, b) in enumerate(zip(p, (3, 5, 5)), 1):
            s = 1 if n > 0 else -1
            for _ in range(abs(n)):
                x = [b*x[k]+s*RAD[(k ^ i) & i]*x[k ^ i] for k in range(4)]
        for t in PARAM:
            assert 1000*x[0]**2 <= sum(a*(d*z)**2 for a, d, z in zip(t[1:], RAD[1:], x[1:]))


def profile(z):
    b = tuple(Q(z[i], 32) for i in (12, 13, 3, 5, 4, 6))
    t = Q(32-z[7]+z[9], 64)
    assert t >= Q(z[9], 32) and z[7] >= 0
    return ((t,) + sum(((1-c, c) for c in b), ())
            + (Q(z[11], 32), 2*t-1, Q(z[10], 32), Q(z[8], 32)))


def expression(data, x, y, t=0, u=1, r=(0,)*7):
    """Lower bound for 8(E+xp0+yy0+tz0) - u times the y coefficient at 8."""
    ans = x + y + t + sum(2*w-w*w for w in r)
    for i, mass, rays in data:
        assert mass >= 0
        m, d = MODE[i], COND[i]
        a = x-sum(w*w*sign(m, g) for g, w in enumerate(r, 1))
        b = y+sum(2*w*sign(m, g) for g, w in enumerate(r, 1))-(u if d == 8 else 0)
        f = min(a*j+b*k+t*l for j, k, l in rays)
        ans += mass*f*(lower_root(d)+(Q(1, ROOT) if f < 0 else 0))/d
    return ans


@lru_cache(None)
def lower(z):
    data = list(lists(profile(z)))
    if z != SPECIAL:
        return max(expression(data, x, 1) for x in (0, 1))-EPS
    x0, y0, lo, x, y, t, u, *r = (Q(a, SCALE) for a in DUAL)
    assert u > 0 and 0 < lo < Q(1, 7)
    assert bound(data, (), (), x0, y0, 1) > lo + EPS
    h = max(upper_energy(a)+t*a for a in (lo, Q(1, 7)))
    assert expression(data, x, y, t, u, r) > 8*h + u*Q(3, 10) + EPS
    return Q(3, 10)


@lru_cache(None)
def certify(z, y3, y5, y15):
    assert z[:3] == (0, 0, 0) and z[3] == 16 and z[11] == -16
    bounds = []
    for e in (1, -1):
        mass = (z[4]+e*y3, z[5]-y5, z[6]+e*y15)
        assert min(mass) >= 0
        for t in PARAM:
            l, a, b, d = t
            val = Q(2*l, 1000) + Q(sum(m*c for m, c in zip(mass, (a, b, d))), 64*l)
            bounds.append(val)
    target = lower(z)
    assert target > 0 and 32*target**2 > min(bounds)**2, (z, y3, y5, y15, target, bounds)


def verify(prefix, source, mask, destination, flags):
    if not __debug__:
        raise SystemExit("Assertions required")
    units()
    table = [tuple(map(int, row.split())) for row in prefix.read_text().splitlines()]
    data, marks = source.read_bytes(), mask.read_bytes()
    assert len(data) == len(marks)*14 == 16048*14
    pro, dst, bits = set(), bytearray(), bytearray()
    tests = hits = 0
    for j, b in enumerate(marks):
        record = data[14*j:14*j+14]
        i = int.from_bytes(record[:2], 'little')-1
        assert 0 <= i < len(table)
        if b != 32:
            assert 0 < b < 32
            assert all(a % 2048 == 0 for a in table[i][3:17])
            z = tuple(a//2048 for a in table[i][3:17])
            assert record[10]-32 == -16
            certify(z, record[12]-32, record[11]-32, record[13]-32)
            tests += 1
            hits += b & 1
            b &= ~1
        if b:
            pro.add(i)
            dst.extend(record)
            bits.append(b)
    destination.write_bytes(dst)
    flags.write_bytes(bits)
    counts = (tests, hits, len(bits), len(pro), len({table[i][0] for i in pro}),
              len({table[i][20:] for i in pro}))
    assert counts == (5108, 3488, 14640, 280, 119, 48), counts


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    records = Path(folder.name)/"fourpure.bin"
    bits = Path(folder.name)/"fourpure.mask"
    verify(octmultisplit.projection(), octmultifourparity.records(),
           octmultifourparity.flags(), records, bits)
    return folder, records, bits


def records(j=0):
    assert j == 0
    return _data()[1]


def flags():
    return _data()[2]


def run():
    _data()
    print("Conductor 120. The regular common support is impossible in the four-mode branch.")


if __name__ == "__main__":
    run()
