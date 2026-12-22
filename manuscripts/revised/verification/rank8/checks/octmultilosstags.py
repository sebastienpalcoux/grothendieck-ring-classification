"""Proper common supports with loss at five, at valuation seven."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultilossangle
import octmultisplit
from octmultifivepairbound import EPS, MODE, SCALE, sign, upper_energy
from octmultilossangle import profile
from octmultimatchangle import by_level, divided, rays

SOURCE = Path(__file__).resolve().with_suffix('.cc')
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Tags 186 99 40726 23596 235",
    "Loss 3 0 1 0 2284",
    "Loss 3 0 1 1 9322",
    "Loss 3 107 0 0 1838",
    "Loss 3 107 0 1 538",
    "Loss 3 107 1 0 44",
    "Loss 3 107 1 1 2216",
    "Loss 7 0 1 0 12964",
    "Loss 7 0 1 1 11520",
]


def stages(pro):
    t, v = pro[0], pro[-3]
    data = list(by_level(pro[:-3]+(2*t-1,)+pro[-2:]))
    assert data[-1] == (4, 5, 1-t, [(0, -1, 0)])
    data[-1] = 4, 5, t-v, [(0, -1, 0)]
    data.append((4, 5, 1-2*t+v, [(0, 0, 0)]))
    return data


def minimum(pro, sig, no5, mode, turn, q):
    active = tuple(MODE[i] for i in range(2, 6) if pro[2*i+2])
    assert active in ((2, 3), (2, 7)) and mode in (0, 1, 2)
    select = active if not mode else (active[mode-1],)
    assert not turn or (all(k == 2 for k in sig) and 2 in select)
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
    for l, d, m, lev in stages(pro):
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


def row_low(x, y, sig):
    return [int(x*SCALE), int(y*SCALE), SCALE]+[0]*(8+2*len(set(sig)))


def proof(row):
    assert all(abs(v) <= 10**6*SCALE for v in row)
    pro = tuple(Q(t, 256) for t in row[:17])
    a, b, c, no5 = row[17:21]
    assert 1 <= a <= b <= 7 and (1 <= c <= 7 or c == -1)
    assert no5 in (0, 1)
    sig = (a, b) if c < 0 else (a, b, c)
    x0, y0, lo = (Q(v, SCALE) for v in row[21:24])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert minimum(pro, sig, 0, 2, 0, row_low(x0, y0, sig))/8 > lo+EPS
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


def filter_records(prefix, records, flags, info, shapes, output, masks, tags, bits):
    cuts = [proof(tuple(map(int, r.split()))) for r in SOURCE.with_suffix('.txt').read_text().splitlines()]
    assert len(cuts) == 48
    cat = [list(map(int, r.split())) for r in prefix.read_text().splitlines()]
    assert len(cat) == 15159
    accepted = {}
    allowed = Counter()
    for line in info.read_text().splitlines():
        pos, l, m, k, positive, *rest = map(int, line.split())
        assert 0 < pos <= len(cat) and l in (3, 7) and m in (0, 107)
        assert 0 <= k < 14 and positive in (0, 1) and len(rest) % 4 == 0
        pro = profile(cat[pos-1])
        assert (pro[6], pro[8], pro[10], pro[12]) == (128, 0, 128*(l == 3), 128*(l == 7))
        for i in range(0, len(rest), 4):
            x, y, z, rep = rest[i:i+4]
            assert rep in (0, 1)
            sig = tuple(sorted((x&7, y&7))) + ((z&7,) if z >= 0 else ())
            no5 = int(l == 7 and k != 1 and m == 0)
            half = int(positive and not rep)
            if any((pro, sig, b, a) in cuts for b in range(1+no5) for a in range(1+half)):
                continue
            allowed[pos] |= 1 << k
            accepted.setdefault((pos, k), [l, m, positive]).extend([x, y, z, rep])
    src, mask, labels = records.read_bytes(), flags.read_bytes(), shapes.read_bytes()
    assert len(src) == 14*len(mask) == 7*len(labels) == 14*169098
    dst, mode, key = bytearray(), bytearray(), bytearray()
    proj = set()
    counts = Counter()
    for i, f in enumerate(mask):
        record = src[14*i:14*i+14]
        pos = record[0]+256*record[1]
        assert 0 < pos <= len(cat) and f in (0, 2, 4, 6)
        k = (labels[2*i]+256*labels[2*i+1]) & allowed[pos]
        if f&2:
            counts[3 if cat[pos-1][7] else 7, bool(k), f&4] += 1
            if not k:
                f -= 2
                if not f:
                    continue
        else:
            assert not k
        proj.add(pos)
        dst.extend(record)
        mode.append(f)
        key.extend(k.to_bytes(2, 'little'))
    assert counts == {(7, False, 0): 13902, (3, False, 0): 12110,
                      (7, True, 4): 4716, (7, True, 0): 3150,
                      (7, False, 4): 2716, (3, False, 4): 2320,
                      (3, True, 4): 1584, (3, True, 0): 228}
    assert Counter(mode) == {0: 124460, 4: 8948, 6: 6300, 2: 3378}
    assert len(accepted) == 58 and len(proj) == 1649
    assert len({cat[p-1][0] for p in proj}) == 261
    assert len({tuple(cat[p-1][20:]) for p in proj}) == 148
    output.write_bytes(dst)
    masks.write_bytes(mode)
    bits.write_bytes(key)
    with tags.open('w') as f:
        for (p, k), (l, m, positive, *v) in sorted(accepted.items()):
            print(p, l, m, k, positive, *v, file=f)


def verify(prefix, records, flags, output, masks, tags, bits):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        root = Path(folder)
        exe, info, shapes = root/SOURCE.stem, root/'tags', root/'shapes'
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute(list(map(str, (exe, prefix, records, flags, info, shapes))),
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
        filter_records(prefix, records, flags, info, shapes, output, masks, tags, bits)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    root = Path(folder.name)
    output, masks = root/'losstags.bin', root/'losstags.flags'
    tags, bits = root/'losstags.tags', root/'losstags.bits'
    verify(octmultisplit.projection(), octmultilossangle.records(), octmultilossangle.flags(),
           output, masks, tags, bits)
    assert output.stat().st_size == 14*143086
    return folder, output, masks, tags, bits


def records(j=0):
    assert j == 0
    return _data()[1]


def flags(j=0):
    assert j == 0
    return _data()[2]


def tags(j=0):
    assert j == 0
    return _data()[3]


def bits(j=0):
    assert j == 0
    return _data()[4]


def run():
    records()
    import octmultipairsaturate
    import octmultiexception
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), records(), octmultipairsaturate.records(),
                  *octmultiexception.branches()) == (251820, 2384, 362, 263)
    print("Conductor 120. Smaller groups with loss, 143086 signed lifts in all.")


if __name__ == "__main__":
    run()
