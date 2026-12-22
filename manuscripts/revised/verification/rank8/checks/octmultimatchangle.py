"""Exact energy checks on matched pairs at valuation seven."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from octmultifivepairbound import MODE, COND, SCALE, EPS, sign, lists, bound, upper_energy
from octmultieightangle import divided
from octmultimirrorbound import profile


def by_level(pro):
    t, y8, v, x8, r = pro[0], *pro[-4:]
    assert 2*t-v == 1
    for i, (l, d) in enumerate(zip(MODE, COND)):
        if d == 5:
            yield l, d, (t+2*r)/3, [(1, 1, 0)]
            yield l, d, 2*(t-r)/3, [(Q(-1, 2), 1, 0)]
            yield l, d, 1-t, [(0, -1, 0)]
            continue
        a, b = pro[2*i+1:2*i+3]
        assert a+b == 1
        if d == 8:
            for e in (1, -1):
                yield l, d, (a+e*x8)/2, [(e, 0, 1)]
                yield l, d, (b+e*y8)/2, [(0, e, -1)]
        else:
            yield l, d, a, [(1, 0, 1), (-1, 0, 1)]
            yield l, d, b, [(0, 1, -1), (0, -1, -1)]


@lru_cache(None)
def rays(l, d, level):
    three = ((1, 1), (Q(-1, 3), 1), (0, Q(-1, 2)))
    if not d % 3:
        three = ((1, 0), (-1, 0), (0, Q(3, 2)), (0, Q(-3, 2)))
    five = (1, -1) if d % 5 == 0 else (1, Q(-1, 5))
    values = set()
    for (x, y, h), (j, k), s, t in product(level, three, five, (1, Q(-1, 7))):
        p = x*j*s*t
        r = (-1 if d == 5 else 2*sign(l, 5))*y*j*s*t
        z = (-1 if d in (5, 8) else 1)*x*k*s*t
        values.add((p, r, z, s, h*s))
    return tuple(values)


def minimum(pro, sig, no5, mode, turn, q):
    active = tuple(MODE[i] for i in range(2, 6) if pro[2*i+2])
    assert active in ((2, 3), (2, 7)) and mode in (0, 1, 2)
    select = active if not mode else (active[mode-1],)
    assert turn == (all(k == 2 for k in sig) and 2 in select)
    masses = Counter()
    for k, t in zip(sig, (4, 4) if len(sig)==2 else (2, 2, 4)):
        indices = (k,) if mode else (k, k ^ active[0] ^ active[1])
        for i in indices:
            if i:
                masses[i] += Q(t, 16 if turn else 8)
    c = [Q(v, SCALE) for v in q]
    x, y, h, u = c[:4]
    r = c[4:11]
    tail = c[11:]
    H = {}
    if no5:
        H = dict(zip(active, tail[:2]))
        tail = tail[2:]
    assert u >= 0 and len(tail) == (2+no5)*len(masses)
    L = x+y+h+sum(2*t-t*t for t in r)
    weights = {}
    for i in sorted(masses):
        v, a = tail[:2]
        b = tail[2] if no5 else 0
        tail = tail[2+no5:]
        weights[i] = (v, a, b)
        assert v > 0 or v == u == 0
        if u:
            L -= masses[i]*u*u/(4*v)
    for l, d, m, lev in by_level(pro):
        assert m >= 0
        if not m:
            continue
        A = x-sum(sign(l, g)*t*t for g, t in enumerate(r, 1))
        if l in select:
            A -= u
        B = y+2*sum(sign(l, g)*t for g, t in enumerate(r, 1))
        v, a, b = weights.get(l, (0, 0, 0))
        options = []
        for p, t, z, s, hs in rays(l, d, tuple(lev)):
            c = a+b*s
            f = divided((A+2*v*c)*p+B*t+h*z, d)
            options.append(f-v*(c*c+Q(p*p, d))+H.get(l, 0)*hs)
        L += m*min(options)
    return L


def proof(row):
    assert all(abs(v) <= 10**6*SCALE for v in row)
    pro = tuple(Q(t, 256) for t in row[:17])
    a, b, c, no5 = row[17:21]
    assert 1 <= a <= b <= 7 and (1 <= c <= 7 or c == -1)
    assert no5 in (0, 1)
    sig = (a, b) if c < 0 else (a, b, c)
    x0, y0, lo = (Q(v, SCALE) for v in row[21:24])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(list(lists(pro)), (), [()], x0, y0, 1) > lo+EPS
    n, rest = row[24], row[25:]
    assert n >= 1
    half = 0
    for k in range(n):
        v, m, t, width = rest[:4]
        assert t in (0, 1) and width > 0
        half |= t
        q = rest[4:4+width]
        rest = rest[4+width:]
        hi = Q(v, SCALE) if k+1 < n else Q(1, 7)
        assert hi > lo
        L = minimum(pro, sig, no5, m, t, q)
        h = Q(q[2], SCALE)
        assert L/8 > max(upper_energy(z)+z*h for z in (lo, hi))+EPS, (float(L/8), float(max(upper_energy(z)+z*h for z in (lo, hi))))
        lo = hi
    assert not rest
    return tuple(row[:17]), sig, no5, half


@lru_cache(None)
def pure_cost(l, d, lev, x, y, h, u, r):
    a = x-sum(sign(l, g)*t*t for g, t in enumerate(r, 1))
    b = y+2*sum(sign(l, g)*t for g, t in enumerate(r, 1))
    return min(divided(a*p + b*t + h*z, d) - (u*t if l == 2 else 0)
               for p, t, z, s, hs in rays(l, d, lev))


def pure(pro, rows):
    assert pro[-4] == Q(-1, 2)
    j = 3 if pro[10] else 7
    c = Q(708 if j == 3 else 417, 1000)
    for row in rows:
        assert len(row) == 14 and all(abs(v) <= 10**6*SCALE for v in row)
        a, b, lo, x, y, h, u, *r = (Q(v, SCALE) for v in row)
        assert Q(94, 1000) <= lo < Q(1, 7) and u >= 0
        z = a+b+1
        f = x+y+h-u*c+sum(2*t-t*t for t in r)
        for l, d, m, level in by_level(pro):
            assert m >= 0
            if m:
                z += m*pure_cost(l, d, tuple(level), a, b, 1, 0, (0,)*7)
                f += m*pure_cost(l, d, tuple(level), x, y, h, u, tuple(r))
        if z/8 <= lo+EPS:
            continue
        if f/8 > max(upper_energy(z)+h*z for z in (lo, Q(1, 7)))+EPS:
            return True
    return False


def project(prefix, records, supports, shapes, signatures, out):
    if not __debug__:
        raise SystemExit("Assertions are required")
    cat = [list(map(int, row.split())) for row in prefix.read_text().splitlines()]
    assert len(cat) == 15159
    data = Path(__file__).with_suffix('.txt').read_text().splitlines()
    rows = [tuple(map(int, row.split())) for row in data]
    assert len(rows) == 61
    cuts = {proof(row) for row in rows[5:]}
    assert len(cuts) == 56
    src, mask, tags = records.read_bytes(), supports.read_bytes(), shapes.read_bytes()
    assert len(src) == 14*len(mask) == 7*len(tags) == 14*1596662
    old = {}
    for line in signatures.read_text().splitlines():
        p, k, *a = map(int, line.split())
        assert not len(a) % 4
        old[p, k] = [tuple(a[i:i+4]) for i in range(0, len(a), 4)]
    keep = {}
    counts, seen, profiles = Counter(), set(), set()
    buf, bits = bytearray(), bytearray()
    kept = bytearray(len(mask))
    accepted = {}
    for pos, v in enumerate(mask):
        if not v & 1:
            continue
        u = tags[2*pos] + (tags[2*pos+1] << 8)
        z = 14*pos
        p = src[z] + (src[z+1] << 8)
        assert 1 <= p <= len(cat) and 0 < u < 1024
        if p not in keep:
            a = profile(cat[p-1])
            pro = tuple(Q(t, 256) for t in a)
            assert [d for d in range(2, 6) if pro[2*d+2]] in ([2, 4], [2, 5])
            assert all(pro[2*d+2] in (0, Q(1, 2)) for d in range(2, 6))
            if a not in profiles:
                assert pure(pro, rows[:5])
                profiles.add(a)
            j = 3 if a[10] else 7
            allow = 0
            for k in range(10):
                for r in old.get((p, k), ()):
                    if r[3]:
                        assert (j,k,r[0],r[1],r[2]) in ((7,3,9,9,-1), (3,3,13,13,-1), (3,7,13,13,-1))
                    sig = tuple(sorted((r[0] & 7, r[1] & 7)))
                    if r[2] >= 0:
                        sig += (r[2] & 7,)
                    no5 = (j == 7 and k != 1) or all(t & 16 for t in r[:3] if t >= 0)
                    if any((a, sig, b, h) in cuts for b in range(1+int(no5))
                           for h in range(2-r[3])):
                        continue
                    allow |= 1 << k
                    accepted.setdefault((p, k), []).extend(r)
            keep[p] = (j, allow)
        j, allowed = keep[p]
        counts[j, 0] += 1
        u &= allowed
        if not u:
            continue
        counts[j, 1] += 1
        if v == 3:
            counts[j, 2] += 1
        kept[pos] = 1
        seen.add(p)
        buf.extend(src[z:z+14])
        bits.extend(u.to_bytes(2, 'little'))
    out[0].write_bytes(buf)
    out[1].write_bytes(bits)
    out[3].write_bytes(kept)
    with out[2].open('w') as f:
        for p, k in sorted(accepted):
            print(p, k, *accepted[p, k], file=f)
    trace = (len(profiles), tuple(tuple(counts[j, k] for k in range(3)) for j in (3, 7)),
             len(seen), len({cat[p-1][0] for p in seen}),
             len({tuple(cat[p-1][20:]) for p in seen}), len(accepted), len(bits)//2)
    assert trace == (152, ((89330, 72200, 43976), (299670, 257367, 69948)),
                     1449, 181, 218, 2577, 329567), trace
    assert len(buf) == 7*len(bits) == 14*sum(kept)
    return trace


@lru_cache(maxsize=1)
def _data():
    import octmultisplit
    import octmultiproper as prior
    folder = TemporaryDirectory()
    path = Path(folder.name)
    out = tuple(path / ("matchangle." + t) for t in ("bin", "bits", "txt", "mask"))
    project(octmultisplit.projection(), prior.records(), prior.supports(), prior.shapes(),
            prior.answers(), out)
    return folder, *out


def records():
    return _data()[1]


def shapes():
    return _data()[2]


def answers():
    return _data()[3]


def supports():
    """One selector bit per proper record, stored as bytes 0 or 1."""
    return _data()[4]


def run():
    records()
    print("Conductor 120. Checked angular bounds on the common supports.")


if __name__ == '__main__':
    run()
