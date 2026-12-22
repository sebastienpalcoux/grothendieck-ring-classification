"""Gram and local character tests on common supports at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmultimatchangle as prior


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
]


def project(prefix, records, shapes, selector, masks, output):
    if not __debug__:
        raise SystemExit("Assertions are required")
    cat = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    assert len(cat) == 15159
    selected = bytearray(selector.read_bytes())
    assert len(selected) == 1596662 and set(selected) == {0, 1}
    positions = (i for i, b in enumerate(selected) if b)
    src, old, new = records.read_bytes(), shapes.read_bytes(), masks.read_bytes()
    assert len(src) == 14*sum(selected) == 7*len(old) == 7*len(new) == 14*329567
    data, bits = bytearray(), bytearray()
    stats = {3: [0]*12, 7: [0]*12}
    seen = set()
    for i, pos in enumerate(positions):
        k = 14*i
        p = src[k]+256*src[k+1]
        assert 1 <= p <= len(cat)
        j = 3 if cat[p-1][7] else 7
        t = new[2*i]+256*new[2*i+1]
        prev = old[2*i]+256*old[2*i+1]
        assert prev and t & prev == t and t < 1024
        counts = stats[j]
        counts[0] += 1
        if not t:
            selected[pos] = 0
            continue
        counts[1] += 1
        for b in range(10):
            counts[2+b] += (t >> b) & 1
        seen.add(p)
        data.extend(src[k:k+14])
        bits.extend(new[2*i:2*i+2])
    for path, raw in zip(output, (data, bits, selected)):
        path.write_bytes(raw)
    trace = (tuple(stats[3]), tuple(stats[7]), len(seen),
             len({cat[p-1][0] for p in seen}), len({cat[p-1][20:] for p in seen}),
             sum(selected))
    assert len(data) == 7*len(bits) == 14*sum(selected)
    assert trace == ((72200, 44664, 32756, 312, 0, 5806, 0, 0, 0, 9386, 0, 0),
                     (257367, 181020, 44652, 40860, 40860, 178164, 0, 0, 68670, 0, 0, 0),
                     602, 44, 80, 225684), trace
    return trace


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    path = Path(folder.name)
    out = tuple(path / ("matchgram." + t) for t in ("bin", "bits", "mask"))
    prefix = octmultisplit.projection()
    src, shapes, sel = prior.records(), prior.shapes(), prior.supports()
    exe, raw = path / "matchgram", path / "all.bits"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(prefix), str(src), str(shapes), str(raw)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    project(prefix, src, shapes, sel, raw, out)
    return folder, *out


def records():
    return _data()[1]


def shapes():
    return _data()[2]


def answers():
    return prior.answers()


def supports():
    return _data()[3]


def run():
    import octmultithreehalf
    import octmultipairrows
    import octmultiadjoint
    from octmultibranches import totals
    first, second = records(), octmultiadjoint.records()
    m, n = first.read_bytes(), second.read_bytes()
    a = {m[i:i+14] for i in range(0, len(m), 14)}
    assert sum(n[i:i+14] in a for i in range(0, len(n), 14)) == 47260
    assert totals(octmultisplit.projection(), octmultithreehalf.records(),
                  octmultipairrows.records(), first, second) == (837792, 5541, 669, 554)
    print("Conductor 120. Checked common supports by the Gram and local moment tests.")


if __name__ == "__main__":
    run()
