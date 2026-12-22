"""Two paired phases and the minimum number of moved positions."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultiphaseangle as prior
import octmultisplit
from octmultimirrorbound import profile
from octmultifixedphase import deficit


def verify(catalog, src, mask, dst):
    if not __debug__:
        raise SystemExit("Assertions are required")
    table = [tuple(map(int, s.split())) for s in catalog.read_text().splitlines()]
    data, flags = src.read_bytes(), mask.read_bytes()
    assert len(data) == 14*len(flags) == 14*458
    bounds, kept, count, ids = {}, bytearray(), Counter(), set()
    for i, f in enumerate(flags):
        a = data[14*i:14*i+14]
        k = a[0]+256*a[1]-1
        assert 0 <= k < len(table) and f in (1, 3)
        p = profile(table[k])
        if p not in bounds:
            bounds[p] = min(deficit(p, u) for u in (0, 1))
        if bounds[p] >= Q(215, 1000):
            assert f == 1
            kept.extend(a)
            count[p] += 1
            ids.add(k)
    assert len(bounds) == 4 and sorted(count.values()) == [96, 102] and len(ids) == 4
    dst.write_bytes(kept)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    dst = Path(folder.name)/"phase.bin"
    verify(octmultisplit.projection(), prior.records(), prior.supports(), dst)
    return folder, dst


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultifourmodes
    import octmultisevenlead
    import octmultipairpeak
    n = totals(octmultisplit.projection(), octmultisevenlead.records(),
               octmultifourmodes.records(), octmultipairpeak.records(), records())
    assert n == (44778, 633, 194, 112)
    print("Conductor 120. The paired orbit bound leaves 198 lifts on disjoint supports.")


if __name__ == "__main__":
    run()
