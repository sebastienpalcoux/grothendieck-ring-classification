"""The shift and two signs on (2,3), v2(D)=7."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairfive as prior
import octmultisplit

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from octmultifivepairbound import SCALE, EPS, sign, lists, bound, upper_energy
from octmultimatchangle import by_level, rays, divided
from octmultimirrorbound import profile


def check(row):
    assert all(abs(t) <= 10**6*SCALE for t in row)
    key = tuple(row[:17])
    pro = tuple(Q(v, 256) for v in key)
    code, kind = row[17:19]
    assert code in (0, 4, 5)
    size = {0:33, 4:40, 5:35}[code]
    assert kind in ((3,4) if not code else (0,1))
    assert len(row) == size + (1 if not code else 2*kind)
    x0, y0, lo, x, y, h, u, *tail = (Q(v, SCALE) for v in row[19:])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(list(lists(pro)), (), [()], x0, y0, 1) > lo + EPS
    r = tail[:7]
    v4 = a4 = b4 = c4 = d4 = v5 = a5 = m = k = cost = 0
    if not code:
        assert u == 0
        m, = tail[7:]
        cost = m*Q(5-kind, 3)
    else:
        if code == 4:
            v4, a4, b4, c4, d4, v5, a5, *weights = tail[7:]
        else:
            v5, a5, *weights = tail[7:]
        if kind:
            m, k = weights
            cost = Q(4,5)*(k+m)
    assert min(u, k, m, v4, v5) >= 0
    score = x+y+h+sum(2*t-t*t for t in r)-cost
    if u:
        if code == 4:
            assert v4 > 0 and v5 > 0
            score -= u*u/8*(1/v4+1/v5)
        else:
            assert v5 > 0
            score -= u*u/(4*v5)
    for l, d, mass, level in by_level(pro):
        assert mass >= 0
        if not mass:
            continue
        A = x-sum(sign(l, g)*t*t for g, t in enumerate(r, 1))-u*(l == 2)
        B = y+2*sum(sign(l, g)*t for g, t in enumerate(r, 1))
        if l == 4:
            assert d == 5
            options = []
            three = ((1, 1), (Q(-1, 3), 1), (0, Q(-1, 2)))
            for (a, b, _), (j, r3), s, w in product(level, three, (1, -1), (1, Q(-1, 7))):
                p, t, z = a*j*s*w, -b*j*s*w, -a*r3*s*w
                c = a4+b4*j+c4*r3+d4*s
                val = divided((A+2*v4*c)*p+B*t+h*z, d)
                options.append(val-v4*(c*c+Q(p*p, d)))
            score += mass*min(options)
        else:
            v = v5 if l == 5 else 0
            a = m if l == 2 else k if l == 3 else 0
            score += mass*min(
                divided((A+2*v*a5)*p+B*t+h*z, d)-v*(a5*a5+Q(p*p, d))-a*t
                for p, t, z, _, _ in rays(l, d, tuple(level)))
    err = score/8-max(upper_energy(z)+h*z for z in (lo, Q(1, 7)))
    assert err > EPS, float(err)
    return key, code, kind


def verify(cat, src, flags, dst, mask):
    cuts = {check(list(map(int, row.split()))) for row in
            SOURCE.with_suffix(".txt").read_text().splitlines()}
    table = [tuple(map(int, row.split())) for row in cat.read_text().splitlines()]
    data, bits = src.read_bytes(), flags.read_bytes()
    assert len(data) == 14*len(bits) == 14*2586
    out, keep = bytearray(), bytearray()
    counts = Counter()
    for i, b in enumerate(bits):
        record = data[14*i:14*i+14]
        if b != 64:
            k = record[0]+256*record[1]-1
            assert 0 <= k < len(table) and record[12] in (16,32,48)
            key = profile(table[k])
            shifted = record[12] != 32
            assert (key, 0, 3+shifted) in cuts
            assert (key, 5, 0) in cuts or shifted and (key, 5, 1) in cuts
            if (key, 4, 0) in cuts or shifted and (key, 4, 1) in cuts:
                continue
            counts[key] += 1
            b &= ~1
            assert b & 7 == 2
        keep.extend(record)
        out.append(b)
    assert len(cuts) == 26
    assert len(out) == 1506 and sorted(counts.values()) == [96, 96, 348]
    dst.write_bytes(keep)
    mask.write_bytes(out)


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 2048 131072 43008 0",
    "Shift 1620 190 6 165684 1536",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"shift", path/"shift.bin", path/"shift.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    verify(*sources, dst, mask)
    assert dst.stat().st_size == 14*1506
    flags = mask.read_bytes()
    assert len(flags) == 1506 and flags.count(64) == 966
    return folder, dst, mask


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    from octmultibranches import totals
    import octmultisevenend
    import octmultiquarterthird
    assert totals(octmultisplit.projection(), octmultisevenend.records(),
                  octmultiquarterthird.records(), records()) == (5962, 55, 19, 21)
    print("Conductor 120. The shift at five leaves 1506 lifts on the paired list.")


if __name__ == "__main__":
    run()
