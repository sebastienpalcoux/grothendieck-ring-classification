"""The small angular bound for four primitive quarter masses."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultifourmesh
import octmultisplit
from octmultimirrorbound import profile

COUNTS = (71, 28, 22)


def verify(prefix, src, out):
    if not __debug__:
        raise SystemExit("Assertions required")
    rows = [tuple(map(int, s.split())) for s in prefix.read_text().splitlines()]
    data = src.read_bytes()
    assert len(data) == 8044*14
    bound = {}
    keep = bytearray()
    used = set()
    for j in range(0, len(data), 14):
        rec = data[j:j+14]
        i = int.from_bytes(rec[:2], "little")-1
        assert 0 <= i < len(rows)
        p = profile(rows[i])
        if p[12] == 64 and p[2] == p[4] == 64 and p[16] == -112:
            if p not in bound:
                bound[p] = octmultifourmesh.angular(p)
                assert bound[p] < Q(205, 100000)
        else:
            used.add(i)
            keep.extend(rec)
    assert len(bound) == 3 and len(keep) == 6796*14
    assert (len(used), len({rows[i][0] for i in used}),
            len({rows[i][20:] for i in used})) == COUNTS
    out.write_bytes(keep)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    dst = Path(folder.name)/"loss.bin"
    verify(octmultisplit.projection(), octmultifourmesh.quarters(), dst)
    return folder, dst


def records():
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultisevenbits
    import octmultipairtransport
    assert totals(octmultisplit.projection(), octmultisevenbits.records(),
                  records(), octmultipairtransport.records()) == (23184, 203, 83, 79)
    print("Conductor 120. A loss below .00205 excludes 1248 quarter lifts.")


if __name__ == "__main__":
    run()
