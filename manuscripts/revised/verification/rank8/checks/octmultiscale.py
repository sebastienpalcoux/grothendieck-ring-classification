"""Weighted angular certificates and the coefficient at five for valuation seven."""
import os
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmultiweights
from octmultimirrorbound import profile
from octmultifivepairbound import MODE, bound, lists, upper_energy, Q, SCALE, EPS

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "Scale 2325 294 25024",
]


def proof(row):
    mode, a, b, c = row[:4]
    prof = tuple(Q(v, 256) for v in row[4:21])
    assert mode in (0, 1, 2) and 1 <= a <= 7 and a <= b <= 7
    assert c == -1 or 1 <= c <= 7
    active = [i for i in range(2, 6) if prof[2*i+2]]
    assert active in ([2, 4], [2, 5]) and all(prof[2*i+2] == Q(1, 2) for i in active)
    target = active if not mode else [active[mode-1]]
    sig = [a, b] if c < 0 else [a, b, c]
    sizes = [4, 4] if c < 0 else [2, 2, 4]
    turn = all(l == 2 for l in sig) and 2 in target
    masses = Counter()
    for l, s in zip(sig, sizes):
        labels = {l}
        if not mode:
            labels.add(l ^ MODE[active[0]] ^ MODE[active[1]])
        for k in labels - {0}:
            masses[MODE.index(k)] += Q(s, 16 if turn else 8)
    labels = [MODE.index(k) for k in range(1, 8) if MODE.index(k) in masses]
    data = list(lists(prof))
    x0, y0, lo = (Q(v, SCALE) for v in row[21:24])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(data, target, [()], x0, y0, 1) > lo + EPS
    hi = Q(1, 7)
    assert len(row) == 35 + 2*len(labels)
    x, y, t, u, *v = (Q(k, SCALE) for k in row[24:])
    assert u >= 0
    weights = dict(zip(labels, zip(v[7::2], v[8::2])))
    assert all(lam > 0 or lam == u == 0 for lam, _ in weights.values())
    val = bound(data, target, [()], x, y, t, u, v[:7], weights)
    if u:
        val -= sum(masses[i]*u*u/(32*weights[i][0]) for i in labels)
    assert val > max(upper_energy(z) + t*z for z in (lo, hi)) + EPS
    assert all(abs(k) <= 10**6*SCALE for k in row)
    return tuple(row[4:21]), (a, b, c), turn


def key(r):
    a, b, c, _ = r
    return (*sorted((a % 8, b % 8)), c % 8 if c >= 0 else -1)


def reduce_masks(catalog, signatures, output):
    cuts = set()
    data = SOURCE.with_suffix(".txt").read_text().splitlines()
    assert len(data) == 229
    for row in data:
        cuts.add(proof(list(map(int, row.split()))))
    five, allowed = defaultdict(int), defaultdict(int)
    results = signatures.read_text().splitlines()
    assert len(results) == 5155
    with output.open('w') as f:
        for row in results:
            pos, k, *choices = map(int, row.split())
            assert 1 <= pos <= len(catalog) and 0 <= k < 10 and choices and len(choices) % 4 == 0
            z = profile(catalog[pos-1])
            left = []
            for i in range(0, len(choices), 4):
                a = choices[i:i+4]
                if z[10] and all(u & 16 for u in a[:3] if u >= 0):
                    continue
                five[pos] |= 1 << k
                s = key(a)
                if (z, s, False) in cuts or (not a[3] and (z, s, True) in cuts):
                    continue
                left.extend(a)
            if left:
                allowed[pos] |= 1 << k
                print(pos, k, *left, file=f)
    return five, allowed


def project(prefix, records, supports, shapes, signatures, out):
    if not __debug__:
        raise SystemExit("Assertions are required")
    catalog = [list(map(int, row.split())) for row in prefix.read_text().splitlines()]
    assert len(catalog) == 15159
    dst, flags, bits, answers = out
    positive, allowed = reduce_masks(catalog, signatures, answers)
    src = records.read_bytes()
    old = supports.read_bytes()
    tags = shapes.read_bytes()
    assert len(src) == 14*len(old) == 7*len(tags) == 14*1708901
    counts = Counter()
    remaining = Counter()
    seen = set()
    data, masks, cases = bytearray(), bytearray(), bytearray()
    for i, flag in enumerate(old):
        j = 14*i
        pos = src[j] + 256*src[j+1]
        assert 1 <= pos <= len(catalog)
        tag = tags[2*i] + 256*tags[2*i+1]
        assert bool(tag) == bool(flag & 1)
        if tag:
            l = 3 if catalog[pos-1][7] else 7
            counts[l, 0] += 1
            if positive[pos] & tag:
                counts[l, 1] += 1
            tag &= allowed[pos]
            if tag:
                counts[l, 2] += 1
                if flag & 2:
                    counts[l, 3] += 1
            else:
                flag -= 1
                if not flag:
                    continue
        data.extend(src[j:j+14])
        masks.append(flag)
        cases.extend(tag.to_bytes(2, 'little'))
        seen.add(pos)
        remaining[flag] += 1
    trace = (tuple(tuple(counts[l, s] for s in range(4)) for l in (3, 7)),
             tuple(remaining[k] for k in range(4)), len(seen),
             len({catalog[i-1][0] for i in seen}),
             len({tuple(catalog[i-1][20:]) for i in seen}), len(masks))
    assert trace == (((140263, 89330, 89330, 61228), (330051, 330051, 299670, 73716)),
                     (802792, 254056, 469398, 134944), 9497, 726, 721, 1661190), trace
    assert len(data) == 14*len(masks) == 7*len(cases)
    dst.write_bytes(data)
    flags.write_bytes(masks)
    bits.write_bytes(cases)
    return trace


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe = path / "octmultiscale"
    src = octmultisplit.projection()
    signed = octmultiweights.records()
    old = octmultiweights.supports()
    tags = octmultiweights.shapes()
    sig = octmultiweights.answers()
    out = tuple(path / ("scale." + t) for t in ("bin", "mask", "bits", "txt"))
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(sig)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    project(src, signed, old, tags, sig, out)
    return folder, *out


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def shapes(j=0):
    assert j == 0
    return _data()[3]


def answers(j=0):
    """Projection, shape and quadruples of three signature codes and a possible repetition bit."""
    assert j == 0
    return _data()[4]


def run():
    records()
    print("Conductor 120. Checked the coefficient at five and weighted angular bounds.")


if __name__ == "__main__":
    run()
