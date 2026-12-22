"""Primitive twist labels and regular groups in the three further pairs."""
import os
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairsieve
import octmultisplit
from octmultifivepairbound import COND, ROOT, check_line, lists, lower_root
from octmultimirrorbound import profile

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "Universal 128000 0 0 0 1024 0 0 2048 43008",
    "Orbit 523 1986",
]


@lru_cache(maxsize=None)
def primitive(r):
    """Sufficient conditions for T' from a first or second moment."""
    p = tuple(Q(k, 256) for k in r)
    if p[6] == 0:
        return False
    assert p[6] == Q(1, 2) and p[8] == 0
    best = -10
    for a in (0, 1):
        val = a + 1
        for i, w, points in lists(p):
            assert w >= 0
            t = min(a*x + (y if i != 2 else 0) for x, y, z in points)
            root = lower_root(COND[i])
            val += w*t/(root + (Q(1, ROOT) if t > 0 else 0))
        best = max(best, val)
    if p[12]:
        assert best > Q(177, 1000)
        return True
    assert p[10] == Q(1, 2)
    return p[13] == Q(-1, 2) and best > Q(2501, 10000)


def project(prefix, src, flags, choices, dst, marked):
    if not __debug__:
        raise SystemExit("Assertions are required")
    cuts = defaultdict(int)
    rows = SOURCE.with_suffix(".txt").read_text().splitlines()
    assert len(rows) == 72
    for line in rows:
        r = list(map(int, line.split()))
        check_line(r)
        cuts[tuple(r[1:18])] |= r[0] % 256
    catalog = [list(map(int, line.split())) for line in prefix.read_text().splitlines()]
    assert len(catalog) == 15159
    allowed = {}
    for line in choices.read_text().splitlines():
        pos, *v = map(int, line.split())
        assert 1 <= pos <= len(catalog) and pos not in allowed and len(v) == 4
        allowed[pos] = tuple(v)
    data, bits = src.read_bytes(), flags.read_bytes()
    assert len(data) == 14 * len(bits) == 14 * 372390
    out, masks = bytearray(), bytearray()
    projections = set()
    counts = Counter()
    active = {}
    for t, b in enumerate(bits):
        off = 14*t
        pos = data[off] + 256*data[off+1]
        assert 1 <= pos <= len(catalog) and 0 < b < 64
        if pos not in active:
            r = profile(catalog[pos-1])
            h = sum(1 << i for i, k in enumerate((6, 10, 8, 12)) if r[k])
            assert h in (3, 9, 10)
            active[pos] = h, primitive(r), cuts[r]
        h, pure, cut = active[pos]
        k = b & 33
        if b & 30:
            counts[h, 0] += 1
            possible = [u if (b >> (1+j)) & 1 and (j == 0 or not pure) else 0
                        for j, u in enumerate(allowed[pos])]
            if any(possible):
                counts[h, 1] += 1
            a, c, d, e = (v & ~cut for v in possible)
            assert not (d or e)
            if h == 3:
                assert a in (0, 32) and not c
                k |= 2 if a else 0
            elif h == 10:
                assert a in (0, 2) and c in (0, 2, 4, 6)
                k |= (2 if a else 0) + 2*c
            else:
                assert not (a or c)
            if k & 30:
                counts[h, 2] += 1
        if not k:
            continue
        counts[h, 3] += 1
        projections.add(pos)
        out.extend(data[off:off+14])
        masks.append(k)
    trace = tuple(tuple(counts[h, i] for i in range(4)) for h in (3, 9, 10))
    summary = (len(projections), len({catalog[p-1][0] for p in projections}),
               len({tuple(catalog[p-1][20:]) for p in projections}), len(masks))
    assert trace == ((64554, 29912, 1624, 61746), (180292, 0, 0, 117072),
                     (126680, 54209, 35627, 84324)), trace
    assert summary == (1681, 522, 295, 263142), summary
    assert len(out) == 14*len(masks) == 14*263142
    dst.write_bytes(out)
    marked.write_bytes(masks)
    return trace, summary


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisplit.projection()
    signed = octmultipairsieve.records()
    flags = octmultipairsieve.supports()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultipairorbit"
    choices = Path(folder.name) / "choices.txt"
    dst = Path(folder.name) / "orbit.bin"
    bits = Path(folder.name) / "orbit.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(flags), str(choices)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    project(src, signed, flags, choices, dst, bits)
    return folder, dst, bits


def records():
    return _data()[1]


def supports():
    """Bit zero for shorter groups, 1 to 3 for eight, 5 for denominator eight."""
    return _data()[2]


def run():
    import octmultisolitary
    import octmultimatchangle
    import octmultipartial
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultisolitary.records(),
                  records(), octmultimatchangle.records(),
                  octmultipartial.records()) == (1204741, 7729, 700, 667)
    print("Conductor 120. Checked the regular groups in the three further pairs.")


if __name__ == "__main__":
    run()
