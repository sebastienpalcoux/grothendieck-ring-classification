"""Two negative types on (2,3), v2(D)=7."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairtwoshift as prior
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

    tag = row[17]
    assert tag in (1, 2, 3) and len(row) == 40 + (tag == 2)
    x0, y0, lo, x, y, h, u, *tail = (Q(v, SCALE) for v in row[18:])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(list(lists(pro)), (), [()], x0, y0, 1) > lo + EPS
    r = tail[:7]
    v4, a4, b4, c4, d4, v5, a5, *weights = tail[7:]
    if tag == 1:
        m, k = weights[0], 0
        cost = m*Q(3, 5)
    elif tag == 2:
        m, k = weights
        cost = m*Q(24, 25) + k*Q(3, 5)
    else:
        m, k = 0, weights[0]
        cost = k*Q(11, 20)
    assert min(u, k, m, v4, v5) >= 0
    score = x+y+h+sum(2*t-t*t for t in r)-cost
    if u:
        assert v4 > 0 and v5 > 0
        score -= u*u/8*(1/v4+1/v5)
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
    return key, tag


def verify(cat, src, flags, dst, mask):
    cuts = {check(list(map(int, row.split()))) for row in
            SOURCE.with_suffix(".txt").read_text().splitlines()}
    table = [tuple(map(int, row.split())) for row in cat.read_text().splitlines()]
    data, bits = src.read_bytes(), flags.read_bytes()
    assert len(data) == 14*len(bits) == 14*1506
    out, keep = bytearray(), bytearray()
    counts = Counter()
    for i, b in enumerate(bits):
        record = data[14*i:14*i+14]
        if b != 64:
            k = record[0]+256*record[1]-1
            assert 0 <= k < len(table) and record[12] in (16,32,48)
            key = profile(table[k])
            if record[12] == 32:
                assert (key, 2) in cuts and (key, 3) in cuts
            else:
                assert (key, 1) in cuts
            counts[key] += 1
        else:
            keep.extend(record)
            out.append(b)
    assert len(cuts) == 4 and sorted(counts.values()) == [96, 96, 348]
    dst.write_bytes(keep)
    mask.write_bytes(out)


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 2048 131072 43008 0",
    "Rows 4 10029 4830",
    "Rows 5 10029 4830",
    "Five 128 128",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"ranks", path/"ranks.bin", path/"ranks.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    verify(*sources, dst, mask)
    assert dst.stat().st_size == 14*966
    flags = mask.read_bytes()
    assert len(flags) == 966 and flags.count(64) == 966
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
    import octmultiquarterlarge
    assert totals(octmultisplit.projection(), octmultisevenend.records(),
                  octmultiquarterlarge.records(), records()) == (5230, 39, 16, 15)
    print("Conductor 120. The two negative types leave 966 lifts.")


if __name__ == "__main__":
    run()
