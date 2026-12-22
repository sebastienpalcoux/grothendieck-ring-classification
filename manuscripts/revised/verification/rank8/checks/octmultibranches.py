"""Merge the disjoint lists and the overlapping cases at valuation seven."""
from pathlib import Path

import octmultisplit
import octmultiproper
import octmultisolitary
import octmultipairsieve
import octmultimatchangle
import octmultipartial


def pair(r):
    p = r[3:20]
    if any(p[:3]) or p[7] or not set(p[3:7]) <= {0, 32768}:
        return False
    return sum(1 << j for j, v in enumerate(p[3:7]) if v) in (3, 5, 9, 10)


def merge(catalog, original, flags, solitary, sieve, first, a, second, b):
    if not __debug__:
        raise SystemExit("Assertions are required")
    rows = [tuple(map(int, s.split())) for s in Path(catalog).read_text().splitlines()]
    assert len(rows) == 15159 and all(len(r) == 84 for r in rows)
    pairs = [pair(r) for r in rows]
    src, old, m, n = (f.read_bytes() for f in (original, flags, a, b))
    assert len({src[j:j+14] for j in range(0, len(src), 14)}) == 1596662
    assert len(src) == 14*len(old) and len(m) == len(n) == len(old) == 1596662
    data = [f.read_bytes() for f in (solitary, sieve, first, second)]
    pos = [0]*4
    table = [[0]*4 for _ in range(4)]
    before, after = [0]*2, [0]*2
    projections = set()
    count = 0
    for i, k in enumerate(old):
        z = 14*i
        rec = src[z:z+14]
        p = rec[0] + 256*rec[1] - 1
        assert 0 <= p < len(rows)
        assert m[i] in (0, 1) and n[i] in (0, 2)
        j = m[i] | n[i]
        assert k in range(4) and j & k == j
        table[k][j] += 1
        if k:
            for h in (2, 3):
                if j & (h-1):
                    assert data[h][pos[h]:pos[h]+14] == rec
                    pos[h] += 14
            if not j:
                continue
        else:
            h = int(pairs[p])
            before[h] += 1
            if data[h][pos[h]:pos[h]+14] != rec:
                continue
            pos[h] += 14
            after[h] += 1
        count += 1
        projections.add(p)
    assert pos == list(map(len, data))
    assert before == [427930, 374862] and after == [385066, 372390]
    assert table == [[802792, 0, 0, 0], [42973, 215643, 0, 0],
                     [185176, 0, 219694, 0], [9188, 20040, 7272, 93884]]
    trace = (count, len(projections), len({rows[p][0] for p in projections}),
             len({rows[p][20:] for p in projections}))
    assert trace == (1313989, 8040, 715, 690), trace
    return trace


def totals(catalog, *paths):
    """Union of subsequent lists. The full fourteen bytes identify a lift."""
    rows = [tuple(map(int, s.split())) for s in catalog.read_text().splitlines()]
    keys = set()
    for path in paths:
        buf = path.read_bytes()
        assert not len(buf) % 14
        keys.update(buf[i:i+14] for i in range(0, len(buf), 14))
    indices = {k[0] + 256*k[1] - 1 for k in keys}
    assert all(0 <= p < len(rows) for p in indices)
    return (len(keys), len(indices), len({rows[p][0] for p in indices}),
            len({rows[p][20:] for p in indices}))


def run():
    merge(octmultisplit.projection(), octmultiproper.records(),
          octmultiproper.supports(), octmultisolitary.records(),
          octmultipairsieve.records(), octmultimatchangle.records(),
          octmultimatchangle.supports(), octmultipartial.records(),
          octmultipartial.supports())
    print("Conductor 120. Merged the four lists at valuation seven.")


if __name__ == "__main__":
    run()
