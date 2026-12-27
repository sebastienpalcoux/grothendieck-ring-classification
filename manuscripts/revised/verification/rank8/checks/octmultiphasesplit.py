"""Separating the two primitive columns on the last disjoint profiles."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultiphaseorbits as prior
import octmultisplit
from octmultifixedphase import deficit
from octmultimirrorbound import profile


def verify(catalog, src, dst):
    if not __debug__:
        raise SystemExit("Assertions required")
    table = [tuple(map(int, s.split())) for s in catalog.read_text().splitlines()]
    data = src.read_bytes()
    assert len(data) == 14*198
    counts, kept, ids, bounds = Counter(), bytearray(), set(), {}
    for i in range(0, len(data), 14):
        a = data[i:i+14]
        k = a[0]+256*a[1]-1
        assert 0 <= k < len(table)
        p = profile(table[k])
        if p not in bounds:
            bounds[p] = min(deficit(p, u) for u in (0, 1))
        key = (p[2], p[4], p[-1], p[-3])
        counts[key] += 1
        assert bounds[p] < Q(273, 1000)
        if key[0] == 0:
            kept.extend(a)
            ids.add(k)
        else:
            assert bounds[p] < Q(228, 1000)
    assert len(bounds) == 2 and counts == {(64, 64, -48, 192): 96,
                                           (0, 128, -80, 224): 102}
    assert len(kept) == 14*102 and len(ids) == 2
    dst.write_bytes(kept)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    dst = Path(folder.name)/"splitphase.bin"
    verify(octmultisplit.projection(), prior.records(), dst)
    return folder, dst


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultifourpure
    import octmultisevenlead
    import octmultipairbalanced
    shared = (octmultisplit.projection(), octmultisevenlead.records(),
              octmultifourpure.records(), octmultipairbalanced.records())
    previous = totals(*shared, prior.records())
    n = totals(*shared, records())
    assert previous == (38562, 546, 181, 103)
    assert n == (38466, 544, 181, 103)
    print("Conductor 120. Separating the primitive columns leaves 102 lifts on disjoint supports.")


if __name__ == "__main__":
    run()
