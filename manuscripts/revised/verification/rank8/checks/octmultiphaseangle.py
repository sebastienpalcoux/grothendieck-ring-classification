"""The two losses at a moved pair of phases, using the first support."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultipairedshift as prior
import octmultisplit
from octmultifivepairbound import SCALE, EPS, sign, lists, bound, upper_energy
from octmultimatchangle import by_level, rays, divided
from octmultimirrorbound import profile


def check(row):
    assert all(abs(t) <= 10**6*SCALE for t in row)
    key = tuple(row[:17])
    pro = tuple(Q(v, 256) for v in key)
    code = row[17]
    assert code in (1, 2) and len(row) == (41 if code == 1 else 36)
    x0, y0, lo, x, y, h, u, *tail = (Q(v, SCALE) for v in row[18:])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(list(lists(pro)), (), [()], x0, y0, 1) > lo+EPS
    r = tail[:7]
    if code == 1:
        v4, a4, b4, c4, d4, v5, a5, k, m = tail[7:]
    else:
        v5, a5, k, m = tail[7:]
        v4 = a4 = b4 = c4 = d4 = 0
    assert min(u, k, m, v4, v5) >= 0
    score = x+y+h+sum(2*t-t*t for t in r)-Q(4, 5)*k-Q(703, 500)*m
    if u:
        if code == 1:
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
            a = m if l == 2 else k+Q(57, 100)*m if l == 3 else 0
            score += mass*min(
                divided((A+2*v*a5)*p+B*t+h*z, d)-v*(a5*a5+Q(p*p, d))-a*t
                for p, t, z, _, _ in rays(l, d, tuple(level)))
    err = score/8-max(upper_energy(z)+h*z for z in (lo, Q(1, 7)))
    assert err > EPS, float(err)
    return key, code


def verify(catalog, src, mask, dst, out):
    if not __debug__:
        raise SystemExit("Assertions are required")
    cuts = {check(list(map(int, s.split()))) for s in
            Path(__file__).with_suffix(".txt").read_text().splitlines()}
    table = [tuple(map(int, s.split())) for s in catalog.read_text().splitlines()]
    data, flags = src.read_bytes(), mask.read_bytes()
    assert len(data) == 14*len(flags) == 14*1790
    kept, signs = bytearray(), bytearray()
    for i, f in enumerate(flags):
        a = data[14*i:14*i+14]
        k = a[0]+256*a[1]-1
        assert 0 <= k < len(table) and f in (1, 3) and a[12] == 32
        p = profile(table[k])
        z = sum(m for m in (1, 2) if f & m and (p, m) not in cuts)
        if z:
            kept.extend(a)
            signs.append(z)
    assert len(cuts) == 6 and Counter(signs) == {1: 198, 3: 260}
    assert len({bytes(kept[j:j+2]) for j in range(0, len(kept), 14)}) == 8
    dst.write_bytes(kept)
    out.write_bytes(signs)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    d = Path(folder.name)
    dst, out = d/"angle.bin", d/"angle.mask"
    verify(octmultisplit.projection(), prior.records(), prior.supports(), dst, out)
    return folder, dst, out


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    from octmultibranches import totals
    import octmultifourmodes
    import octmultipairpeak
    n = totals(octmultisplit.projection(), octmultifourmodes.other(),
               octmultifourmodes.records(), octmultipairpeak.records(), records())
    assert n == (88968, 1268, 217, 143)
    print("Conductor 120. The two losses at a moved pair leave 458 signed lifts.")


if __name__ == "__main__":
    run()
