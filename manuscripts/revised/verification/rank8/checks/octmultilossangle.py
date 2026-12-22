"""Angular test for single groups of eight with loss at five."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultilosspair
import octmultisplit
from octmultifivepairbound import EPS, MODE, SCALE, bound, lists, upper_energy


def check_line(row):
    mask, profile = row[0], tuple(Q(a, 256) for a in row[1:18])
    target = [i for i in range(2, 6) if profile[2*i + 2] != 0]
    assert len(target) == 2 and all(profile[2*i + 2] == Q(1, 2) for i in target)
    mode, mask = divmod(mask, 256)
    assert mode in (0, 1, 2)
    delta = MODE[target[0]] ^ MODE[target[1]]
    if mode:
        target, delta = (target[mode-1],), 0
    labels = [i for i, m in enumerate(MODE) if mask >> m & 1]
    assert labels and sum(1 << MODE[i] for i in labels) == mask
    groups = set()
    for i in labels:
        g = tuple(j for j, m in enumerate(MODE) if m in (MODE[i], MODE[i] ^ delta))
        assert set(g) <= set(labels) and not set(g) & set(target)
        groups.add(g)
    template = list(profile)
    t, v = template[0], template[-3]
    template[-3] = 2*t - 1
    data = list(lists(template))
    i, mass, rays = data[-1]
    assert i == 6 and mass == 1-t and rays[0][:2] == (0, 1)
    data[-1] = i, t-v, rays
    x0, y0, lo = (Q(v, SCALE) for v in row[18:21])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(data, target, groups, x0, y0, 1) > lo + EPS
    n = row[21]
    assert n >= 1
    width = 12 + 2*len(labels)
    assert len(row) == 22 + width*n
    for l in range(n):
        pos = 22 + l*width
        hi, x, y, t, u, *v = (Q(k, SCALE) for k in row[pos:pos+width])
        if l + 1 == n:
            hi = Q(1, 7)
        assert lo < hi <= Q(1, 7) and u >= 0
        weights = dict(zip(labels, zip(v[7::2], v[8::2])))
        assert all(lam > 0 or lam == u == 0 for lam, _ in weights.values())
        b = bound(data, target, groups, x, y, t, u, v[:7], weights)
        assert b > max(upper_energy(z) + t*z for z in (lo, hi)) + EPS
        lo = hi
    assert all(abs(k) <= 10**6*SCALE for k in row)


def profile(prefix):
    z = prefix[3:20]
    assert not any(z[j] for j in (0, 1, 2)) and z[7] > 0
    assert all(a % 256 == 0 for a in z)
    z = [a // 256 for a in z]
    r, v, x, y = z[8:12]
    assert (v-z[7]) % 2 == 0
    out = [(256+v-z[7]) // 2]
    for t in (12, 13, 3, 5, 4, 6):
        out.extend([256-z[t], z[t]])
    return tuple(out + [y, v, x, r])


def verify(prefix, records, flags, output, masks):
    if not __debug__:
        raise SystemExit("Assertions required")
    covered = defaultdict(int)
    for line in Path(__file__).with_suffix('.txt').read_text().splitlines():
        row = tuple(map(int, line.split()))
        check_line(row)
        covered[row[1:18]] |= row[0] % 256
    assert len(covered) == 17
    cat = [list(map(int, r.split())) for r in prefix.read_text().splitlines()]
    lifts = records.read_bytes()
    mask = flags.read_bytes()
    assert len(cat) == 15159 and len(lifts) == 14*len(mask) == 14*184666
    kept, labels = bytearray(), bytearray()
    sig = Counter()
    proj = set()
    for i, m in enumerate(mask):
        b = lifts[14*i:14*i+14]
        pos = b[0]+256*b[1]
        assert 0 < pos <= len(cat)
        if m & 1:
            code = (m & ~7) >> 2
            assert code in (2, 16, 32)
            assert covered[profile(cat[pos-1])] & code
            sig[code] += 1
            m &= 6
            if not m:
                continue
        assert m in (0, 2, 4, 6)
        kept.extend(b)
        labels.append(m)
        proj.add(pos)
    assert sig == {2: 10772, 16: 2368, 32: 4624}
    assert len(kept) == 14*169098 and len(proj) == 1767
    assert len({cat[p-1][0] for p in proj}) == 286
    assert len({tuple(cat[p-1][20:]) for p in proj}) == 197
    assert Counter(labels) == {0: 124460, 2: 29390, 4: 3912, 6: 11336}
    output.write_bytes(kept)
    masks.write_bytes(labels)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name)/'lossangle.bin'
    masks = Path(folder.name)/'lossangle.flags'
    verify(octmultisplit.projection(), octmultilosspair.records(),
           octmultilosspair.flags(), output, masks)
    return folder, output, masks


def records(j=0):
    assert j == 0
    return _data()[1]


def flags(j=0):
    assert j == 0
    return _data()[2]


def run():
    records()
    print("Conductor 120. No common group of eight with loss.")


if __name__ == "__main__":
    run()
