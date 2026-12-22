"""Paired movement of the diagonal at five in the disjoint case."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultifixedphase as prior
import octmultisplit
from octmultimirrorbound import profile


def verify(catalog, src, mask, dst, out):
    if not __debug__:
        raise SystemExit("Assertions are required")
    table = [tuple(map(int, s.split())) for s in catalog.read_text().splitlines()]
    data, flags = src.read_bytes(), mask.read_bytes()
    assert len(data) == 14*len(flags) == 14*6556
    kept, signs = bytearray(), bytearray()
    bounds = {}
    changes = Counter()
    for i, f in enumerate(flags):
        a = data[14*i:14*i+14]
        k = a[0]+256*a[1]-1
        assert 0 <= k < len(table) and f in (1, 3)
        p = profile(table[k])
        if p not in bounds:
            bounds[p] = min(prior.deficit(p, u) for u in (0, 1))
            assert bounds[p] < Q(273, 1000)
        y = abs(a[12]-32)
        assert y in (0, 16)
        if y or bounds[p] < Q(138, 1000):
            changes[f, y] += 1
            f = 0
        if f:
            kept.extend(a)
            signs.append(f)
    assert len(bounds) == 20
    assert changes == {(1, 16): 2820, (1, 0): 1034, (3, 16): 912}
    assert Counter(signs) == {1: 1462, 3: 328}
    assert len({bytes(kept[j:j+2]) for j in range(0, len(kept), 14)}) == 33
    dst.write_bytes(kept)
    out.write_bytes(signs)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    d = Path(folder.name)
    dst, out = d/"shift.bin", d/"shift.mask"
    cat, src = octmultisplit.projection(), prior.records()
    verify(cat, src, prior.supports(), dst, out)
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
                  octmultipairpeak.records(), records()) == (133312, 1630, 265, 161)
    print("Conductor 120. The shifted phases leave 1790 lifts on disjoint supports.")


if __name__ == "__main__":
    run()
