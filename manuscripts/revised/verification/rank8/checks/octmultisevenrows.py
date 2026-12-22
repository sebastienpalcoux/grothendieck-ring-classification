"""Seven pure energy bounds on lifts of valuation seven."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultilossq
import octmultisplit
from octmultifivepairbound import EPS, SCALE, bound, lists, upper_energy
from octmultimirrorbound import profile


def covered():
    ans = set()
    for line in Path(__file__).with_suffix(".txt").read_text().splitlines():
        a = tuple(map(int, line.split()))
        assert len(a) == 30
        pro = tuple(Q(i, 256) for i in a[:17])
        x0, y0, lo, x, y, h, *r = (Q(i, SCALE) for i in a[17:])
        L = list(lists(pro))
        assert 0 < lo < Q(1, 7)
        assert bound(L, (), (), x0, y0, 1) > lo + EPS
        assert bound(L, (), (), x, y, h, r=r) > max(
            upper_energy(t) + h*t for t in (lo, Q(1, 7))) + EPS
        ans.add(a[:17])
    return ans


def verify(prefix, source, dst):
    if not __debug__:
        raise SystemExit("Assertions required")
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    cuts = covered()
    reject = {i for i, row in enumerate(table, 1)
              if not any(row[3+k] for k in (0, 1, 2, 7)) and profile(row) in cuts}
    counts = Counter()
    keep = set()
    raw = source.read_bytes()
    assert len(raw) == 14*124460
    with dst.open('wb') as f:
        for j in range(0, len(raw), 14):
            i = int.from_bytes(raw[j:j+2], 'little')
            assert 1 <= i <= len(table)
            if i in reject:
                counts[profile(table[i-1])] += 1
            else:
                keep.add(i)
                f.write(raw[j:j+14])
    assert [counts[z] for z in sorted(cuts)] == [1116, 648, 168, 304, 100, 12, 1088]
    assert dst.stat().st_size == 14*121024 and len(keep) == 1514
    assert len({table[i-1][0] for i in keep}) == 242
    assert len({table[i-1][20:] for i in keep}) == 117


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/'rows7.bin'
    verify(octmultisplit.projection(), octmultilossq.records(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    import octmultipairmixed
    import octmultidisjointangle
    import octmultiintegralpair
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), records(), octmultipairmixed.records(),
                  octmultidisjointangle.records(), octmultiintegralpair.records()
                  ) == (149538, 1844, 281, 192)
    print("Conductor 120. Seven pure bounds remove 3436 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
