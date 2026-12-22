"""Vanishing of odd images and signed estimates on the first support."""
import os
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultidisjoint
import octmultisplit
from octmultifivepairbound import SCALE, EPS, sign, lists, bound, upper_energy
from octmultimatchangle import by_level, minimum, rays, divided
from octmultimirrorbound import profile

SOURCE = Path(__file__).resolve().with_suffix(".cc")


def cost(pro, row):
    x, y, h, u, *tail = (Q(v, SCALE) for v in row)
    r = tail[:7]
    v4, a4, b4, c4, d4, v5, a5 = tail[7:]
    assert u >= 0 and (v4 > 0 or u == v4 == 0) and (v5 > 0 or u == v5 == 0)
    score = x+y+h+sum(2*t-t*t for t in r)
    if u:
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
            for (a, b, _), (j, k), s, w in product(level, three, (1, -1), (1, Q(-1, 7))):
                p, t, z = a*j*s*w, -b*j*s*w, -a*k*s*w
                c = a4+b4*j+c4*k+d4*s
                val = divided((A+2*v4*c)*p+B*t+h*z, d)
                options.append(val-v4*(c*c+Q(p*p, d)))
            score += mass*min(options)
        else:
            v = v5 if l == 5 else 0
            score += mass*min(
                divided((A+2*v*a5)*p+B*t+h*z, d)-v*(a5*a5+Q(p*p, d))
                for p, t, z, _, _ in rays(l, d, tuple(level)))
    return score


def check(row):
    assert all(abs(v) <= 10**6*SCALE for v in row)
    key = tuple(row[:17])
    pro = tuple(Q(v, 256) for v in key)
    code = row[17]
    assert code in (4, 5)
    x0, y0, lo = (Q(v, SCALE) for v in row[18:21])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(list(lists(pro)), (), [()], x0, y0, 1) > lo+EPS
    n, rest = row[21], row[22:]
    size = 18 if code == 4 else 13
    assert n >= 1
    for j in range(n):
        t, vals = rest[0], rest[1:1+size]
        rest = rest[1+size:]
        hi = Q(t, SCALE) if j+1 < n else Q(1, 7)
        assert lo < hi <= Q(1, 7)
        h = Q(vals[2], SCALE)
        v = (cost(pro, vals) if code == 4 else minimum(pro, (5, 5), 0, 1, False, vals))/8
        assert v > max(upper_energy(z)+h*z for z in (lo, hi))+EPS, float(v-max(upper_energy(z)+h*z for z in (lo, hi)))
        lo = hi
    assert not rest
    return key, code


def verify(prefix, records, output, mask):
    if not __debug__:
        raise SystemExit("Assertions required")
    cuts = {check(list(map(int, row.split()))) for row in SOURCE.with_suffix(".txt").read_text().splitlines()}
    cat = [tuple(map(int, row.split())) for row in prefix.read_text().splitlines()]
    src, dst, flags = records.read_bytes(), bytearray(), bytearray()
    assert len(src) == 14*15802
    for i in range(0, len(src), 14):
        j = src[i]+256*src[i+1]
        key = profile(cat[j-1])
        f = sum(1 << (k-4) for k in (4, 5) if (key, k) not in cuts)
        if f:
            flags.append(f)
            dst.extend(src[i:i+14])
    assert len(cuts) == 48 and len(flags) == 12468
    assert Counter(flags) == {1: 9240, 3: 3228}
    output.write_bytes(dst)
    mask.write_bytes(flags)


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions required")
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, flags = path/"angle", path/"angle.bin", path/"angle.mask"
    inputs = octmultisplit.projection(), octmultidisjoint.records()
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, inputs)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == [
        "unit classes 32768 with odd projections 32768 reduction at eight 512",
        "Contact 13 1664 1664",
    ], p.stdout
    verify(*inputs, dst, flags)
    return folder, dst, flags


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    import octmultilossq
    import octmultipairnine
    import octmultiintegralpair
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultilossq.records(),
                  octmultipairnine.records(), records(),
                  octmultiintegralpair.records()) == (161518, 1938, 290, 193)
    print("Conductor 120. Disjoint supports at (2,3), 12468 lifts after the signed estimates.")


if __name__ == "__main__":
    run()
