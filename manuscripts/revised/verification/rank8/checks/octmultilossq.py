"""Angles at valuation seven with two half masses and a loss."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultilossadj
import octmultisplit
from octmultifivepairbound import EPS, SCALE, sign, upper_energy
from octmultilossangle import profile
from octmultilosstags import stages, minimum, row_low
from octmultimatchangle import divided, rays

WITNESS = Path(__file__).resolve().with_suffix('.txt')


def value(pro, k, e, row):
    weights = {5: Q(1)} if k == 5 else {4: Q(5, 14) if e else Q(1, 2), 5: Q(1, 2)}
    x, y, h, u, *tail = (Q(v, SCALE) for v in row)
    assert u >= 0 and len(tail) == 7+2*len(weights)
    r, tail = tail[:7], tail[7:]
    score = x+y+h+sum(2*t-t*t for t in r)
    terms = {}
    for i, m in weights.items():
        v, a = tail[:2]
        tail = tail[2:]
        terms[i] = (v, a)
        assert v > 0 or u == v == 0
        if u:
            score -= m*u*u/(4*v)
    for l, d, mass, level in stages(pro):
        assert mass >= 0
        if not mass:
            continue
        A = x-sum(sign(l, g)*t*t for g, t in enumerate(r, 1))
        A -= u*((l == 2)+Q(e*(l == 4), 7))
        B = y+2*sum(sign(l, g)*t for g, t in enumerate(r, 1))
        v, a = terms.get(l, (0, 0))
        c = Q(8, 7) if e and l == 4 else Q(1)
        score += mass*min(
            divided((A+2*v*a*c)*p+B*t+h*z, d)-v*(c*a*a+Q(p*p, d))
            for p, t, z, _, _ in rays(l, d, tuple(level)))
    return score


def check(row):
    assert all(abs(v) <= 10**6*SCALE for v in row)
    key = tuple(row[:17])
    pro = tuple(Q(v, 256) for v in key)
    k, e = row[17:19]
    assert k in (4, 5) and e in (-1, 0, 1)
    if e:
        assert k == 4 and (key[0], key[-3], key[-1]) == (224, 224, -112)
    x, y, lo = (Q(v, SCALE) for v in row[19:22])
    assert Q(94, 1000) <= lo < Q(1, 7)
    sig = (k, 5)
    assert minimum(pro, sig, 0, 1, 0, row_low(x, y, sig))/8 > lo+EPS
    n, rest = row[22], row[23:]
    size = 11+2*len(set(sig))
    assert n >= 1
    for j in range(n):
        t, vals = rest[0], rest[1:1+size]
        rest = rest[1+size:]
        hi = Q(t, SCALE) if j+1 < n else Q(1, 7)
        assert lo < hi <= Q(1, 7)
        h = Q(vals[2], SCALE)
        v = value(pro, k, e, vals)/8
        assert v > max(upper_energy(z)+h*z for z in (lo, hi))+EPS
        lo = hi
    assert not rest
    return key, k, e


def verify(prefix, records, output):
    if not __debug__:
        raise SystemExit("Assertions required")
    cuts = {check(list(map(int, row.split()))) for row in WITNESS.read_text().splitlines()}
    assert len(cuts) == 13
    cat = [tuple(map(int, row.split())) for row in prefix.read_text().splitlines()]
    src, dst = records.read_bytes(), bytearray()
    assert len(cat) == 15159 and len(src) == 14*125372
    seen, dropped, profiles = set(), set(), set()
    for i in range(0, len(src), 14):
        j = src[i]+256*src[i+1]
        assert 0 < j <= len(cat)
        z = cat[j-1][3:20]
        if (z[7] and not any(z[k] for k in (0, 1, 2, 5)) and z[3] == 32768
                and sorted([z[4], z[6]]) == [0, 32768]):
            assert z[4] == 32768
            pro = profile(cat[j-1])
            assert (pro, 5, 0) in cuts
            assert (pro, 4, 0) in cuts or all((pro, 4, s) in cuts for s in (-1, 1))
            dropped.add(j)
            profiles.add(pro)
            continue
        seen.add(j)
        dst.extend(src[i:i+14])
    assert (len(profiles), len(dropped), len(seen)) == (6, 10, 1571)
    assert len({cat[j-1][0] for j in seen}) == 251
    assert len({cat[j-1][20:] for j in seen}) == 117
    assert len(dst) == 14*124460
    output.write_bytes(dst)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name)/'lossq.bin'
    verify(octmultisplit.projection(), octmultilossadj.records(), output)
    return folder, output


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    records()
    print("Conductor 120. No such pairs with loss, 124460 signed lifts in all.")


if __name__ == "__main__":
    run()
