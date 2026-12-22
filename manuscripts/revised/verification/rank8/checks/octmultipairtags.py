"""Valuation seven. Smaller groups in the three further pairs."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

from octmultifivepairbound import EPS, SCALE, bound, lists, lower_root, sign, upper_energy
from octmultimatchangle import by_level, divided, proof, profile

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Further 1155 351 1310 151454",
    "Match 3 0 0 0 144",
    "Match 3 0 0 1 2604",
    "Match 3 0 1 0 6288",
    "Match 3 0 1 1 19464",
    "Match 3 107 0 0 12396",
    "Match 3 107 0 1 2764",
    "Match 3 107 1 0 4752",
    "Match 3 107 1 1 6230",
    "Match 9 0 0 0 8878",
    "Match 9 0 0 1 4922",
    "Match 9 0 1 0 18286",
    "Match 9 0 1 1 31902",
    "Match 10 0 0 0 18792",
    "Match 10 0 1 0 10324",
    "Match 10 0 1 1 3708",
]


def three(row):
    """Two groups of four, with separation at three."""
    assert len(row) == 48 and all(abs(v) <= 10**6*SCALE for v in row)
    assert row[17:21] == (4, 4, -1, 2)
    pro = tuple(Q(v, 256) for v in row[:17])
    assert pro[6] == pro[10] == Q(1, 2) and not pro[8] and not pro[12]
    a, b, lo = (Q(v, SCALE) for v in row[21:24])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(list(lists(pro)), (), [()], a, b, 1) > lo+EPS
    assert row[24:29] == (1, 1428571, 0, 0, 19)
    x, y, h, u, *q = (Q(v, SCALE) for v in row[29:])
    rates = q[:7]
    mult = {2: q[7], 3: q[8]}
    weights = {4: q[9:12], 5: q[12:15]}
    val = x+y+h+sum(2*v-v*v for v in rates)
    assert u >= 0
    for v, a, b in weights.values():
        assert v > 0 or v == u == 0
        if u:
            val -= u*u/(4*v)
    for l, d, mass, level in by_level(pro):
        assert mass >= 0
        if not mass:
            continue
        A = x-sum(sign(l, g)*t*t for g, t in enumerate(rates, 1))
        if l in mult:
            A -= u
        B = y+2*sum(sign(l, g)*t for g, t in enumerate(rates, 1))
        v, a, b = weights.get(l, (0, 0, 0))
        pairs = ((1, 1), (Q(-1, 3), 1), (0, Q(-1, 2))) if d % 3 else (
            (1, 0), (-1, 0), (0, Q(3, 2)), (0, Q(-3, 2)))
        five = (1, Q(-1, 5)) if d % 5 else (1, -1)
        options = []
        for (X, Y, H), (j, k), s, w in product(level, pairs, five, (1, Q(-1, 7))):
            p = X*j*s*w
            t = (-1 if d == 5 else 2*sign(l, 5))*Y*j*s*w
            z = (-1 if d in (5, 8) else 1)*X*k*s*w
            c = a+b*j
            f = divided((A+2*v*c)*p+B*t+h*z, d)
            options.append(f-v*(c*c+Q(p*p, d))+mult.get(l, 0)*H*j)
        val += mass*min(options)
    assert val/8 > max(upper_energy(z)+z*h for z in (lo, Q(1, 7)))+EPS
    return tuple(row[:17])


def bounds():
    data = SOURCE.with_suffix(".txt").read_text().splitlines()
    rows = [tuple(map(int, t.split())) for t in data]
    assert len(rows) == 86
    weights = (1, 1, Q(2, 3), 1, Q(1, 2)+Q(23, 48), Q(3, 2), Q(1, 2))
    assert sum(a/lower_root(d) for a, d in zip(weights, (12, 60, 8, 40, 5, 120, 24))) < Q(149, 100)
    return ({proof(row) for row in rows if row[20] != 2},
            {three(row) for row in rows if row[20] == 2})


def project(prefix, signed, flags, info, raw, out):
    if not __debug__:
        raise SystemExit("Assertions are required")
    cat = [list(map(int, row.split())) for row in prefix.read_text().splitlines()]
    assert len(cat) == 15159
    cuts, sep = bounds()
    src, mask, tags = signed.read_bytes(), flags.read_bytes(), raw.read_bytes()
    assert len(src) == 14*len(mask) == 7*len(tags) == 14*245754
    allowed = Counter()
    accepted = {}
    for line in info.read_text().splitlines():
        p, m, k, ind, plus, miss, *a = map(int, line.split())
        assert 0 < p <= len(cat) and m in (3, 9, 10) and 0 <= k < 14 and not len(a) % 4
        pro = profile(cat[p-1])
        assert (pro[6], pro[8], pro[10], pro[12]) == (
            128*(m != 10), 0, 128*(m != 9), 128*(m != 3))
        if m == 10:
            assert k == 0 and pro[13] == pro[15] == 0 and pro[16] >= -112 and pro[0] <= 256
            assert all(a[i:i+3] == [7, 7, 23] for i in range(0, len(a), 4))
            continue
        for i in range(0, len(a), 4):
            codes = tuple(v for v in a[i:i+3] if v >= 0)
            sig = tuple(sorted((codes[0]&7, codes[1]&7))) + tuple(v&7 for v in codes[2:])
            no5 = (m == 9 and k != 1) or (ind == 107 and all(v < 16 for v in codes))
            half = bool(plus and not a[i+3])
            if any((pro, sig, b, h) in cuts for b in range(1+int(no5)) for h in range(1+int(half))):
                continue
            if miss and len(sig)==2 and set(sig) <= {4, 5} and pro in sep:
                continue
            allowed[p] |= 1 << k
            accepted.setdefault((p, k), [ind, plus, miss]).extend(a[i:i+4])
    counts = Counter()
    buf, bits, dst = bytearray(), bytearray(), bytearray()
    seen, pair = set(), set()
    for pos, flag in enumerate(mask):
        u = tags[2*pos] + (tags[2*pos+1] << 8)
        z = 14*pos
        p = src[z] + (src[z+1] << 8)
        assert 1 <= p <= len(cat) and 0 < flag < 48
        if flag & 1:
            pro = profile(cat[p-1])
            m = 3 if not pro[12] else 9 if not pro[10] else 10
            counts[m, 0] += 1
            counts[m, 1] += int(bool(u))
            u &= allowed[p]
            if not u:
                flag -= 1
            else:
                counts[m, 2] += 1
                pair.add(p)
        else:
            assert not u
        if flag:
            buf.extend(src[z:z+14])
            dst.append(flag)
            bits.extend(u.to_bytes(2, "little"))
            seen.add(p)
    out[0].write_bytes(buf)
    out[1].write_bytes(dst)
    out[2].write_bytes(bits)
    with out[3].open("w") as f:
        for p, k in sorted(accepted):
            print(p, k, *accepted[p, k], file=f)
    trace = (tuple(tuple(counts[m, j] for j in range(3)) for m in (3, 9, 10)),
             len(accepted), len(pair), len({cat[p-1][0] for p in pair}), len(dst),
             len(seen), len({cat[p-1][0] for p in seen}), len({tuple(cat[p-1][20:]) for p in seen}))
    assert trace == (((54642, 31062, 5916), (63988, 36824, 35000), (32824, 3708, 0)),
                     509, 299, 179, 181389, 1254, 435, 235), trace
    assert len(buf) == 7*len(bits) == 14*len(dst)
    return trace


@lru_cache(maxsize=1)
def _data():
    import octmultipairrows
    import octmultisplit
    src = octmultisplit.projection()
    signed = octmultipairrows.records()
    flags = octmultipairrows.supports()
    root = TemporaryDirectory()
    d = Path(root.name)
    exe, info, raw = d/"tags", d/"tags.info", d/"tags.raw"
    out = tuple(d/("tags."+t) for t in ("bin", "mask", "bits", "txt"))
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(flags), str(info), str(raw)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    project(src, signed, flags, info, raw, out)
    return root, *out


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def shapes(j=0):
    assert j == 0
    return _data()[3]


def signatures(j=0):
    assert j == 0
    return _data()[4]


def run():
    import octmultisplit
    import octmultithreegram
    import octmultimatchgram
    import octmultibalance
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultithreegram.records(), records(),
                  octmultimatchgram.records(), octmultibalance.records()) == (714763, 4672, 604, 490)
    print("Conductor 120. Checked the smaller groups in the further pairs.")


if __name__ == "__main__":
    run()
