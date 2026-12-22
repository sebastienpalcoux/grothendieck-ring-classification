"""A fixed diagonal on the primitive phases for the disjoint pair."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultidifference as prior
import octmultisplit
from octmultifivepairbound import COND, ROOT, lists, lower_root
from octmultimirrorbound import profile

SOURCE = Path(__file__).with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "Primitive test 11080 13 1664 1664",
]


def deficit(pro, u):
    """Upper bound using the two vacuum identities, with u=0 or 1."""
    a = 1+1/lower_root(3) - (1+u)*lower_root(8)
    for i, w, L in lists(tuple(Q(x, 256) for x in pro)):
        d = COND[i]
        assert w >= 0
        v = min(u*p + (d not in (8, 24))*q for p, q, z in L)
        a -= w*v*(lower_root(Q(8, d)) + int(v < 0)*Q(1, ROOT))
    return a+Q(1, 10**8)


def verify(catalog, src, mask, dst, out):
    if not __debug__:
        raise SystemExit("Assertions are required")
    table = [tuple(map(int, s.split())) for s in catalog.read_text().splitlines()]
    data, flags = src.read_bytes(), mask.read_bytes()
    assert len(data) == 14*len(flags) == 14*11080
    kept, signs = bytearray(), bytearray()
    bounds = {}
    removed = Counter()
    for i, f in enumerate(flags):
        a = data[14*i:14*i+14]
        k = a[0]+256*a[1]-1
        assert 0 <= k < len(table) and f in (1, 2, 3)
        p = profile(table[k])
        if p not in bounds:
            bounds[p] = min(deficit(p, u) for u in (0, 1))
        if bounds[p] < Q(23, 1000):
            removed[p] += 1
        else:
            kept.extend(a)
            signs.append(f)
    assert (len(bounds), len(removed), sum(removed.values())) == (30, 10, 4524)
    assert Counter(signs) == {1: 5316, 3: 1240}
    dst.write_bytes(kept)
    out.write_bytes(signs)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    d = Path(folder.name)
    dst, out = d/"fixed.bin", d/"fixed.mask"
    cat, src = octmultisplit.projection(), prior.records()
    verify(cat, src, prior.supports(), dst, out)
    exe = d/"fixed"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(cat), str(src)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    return folder, dst, out


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    import octmultisevenrows
    import octmultipairpeak
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultisevenrows.records(),
                  octmultipairpeak.records(), records()) == (138078, 1661, 265, 161)
    print("Conductor 120. The primitive phase test leaves 6556 lifts on disjoint supports.")


if __name__ == "__main__":
    run()
