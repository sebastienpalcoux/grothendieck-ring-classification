"""Mixed character and coordinate tests on common supports at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmultimatchgram as prior


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
]


TAGS = (
    (3, 0, 3, 3, 29, 0),
    (3, 0, 10, 10, 4, 0),
    (3, 0, 10, 10, 5, 0),
    (3, 0, 10, 10, 20, 0),
    (3, 0, 10, 10, 29, 0),
    (3, 1, 7, 29, -1, 0),
    (3, 1, 14, 20, -1, 0),
    (3, 3, 13, 13, -1, 0),
    (3, 3, 13, 13, -1, 1),
    (3, 7, 13, 13, -1, 0),
    (3, 7, 13, 13, -1, 1),
    (3, 7, 13, 20, -1, 0),
    (9, 0, 10, 10, 2, 0),
    (9, 1, 10, 2, -1, 0),
    (9, 1, 26, 2, -1, 0),
    (9, 2, 10, 2, -1, 0),
    (9, 3, 9, 9, -1, 0),
    (9, 3, 9, 9, -1, 1),
    (9, 3, 9, 20, -1, 0),
    (9, 3, 26, 26, -1, 0),
    (9, 6, 2, 10, -1, 0),
    (9, 6, 4, 25, -1, 0),
    (9, 6, 17, 25, -1, 0),
)
COUNTS += ["tag " + " ".join(map(str, u)) for u in TAGS]


def project(prefix, records, shapes, selector, masks, output):
    if not __debug__:
        raise SystemExit("Assertions are required")
    cat = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    assert len(cat) == 15159
    selected = bytearray(selector.read_bytes())
    assert len(selected) == 1596662 and set(selected) == {0, 1}
    positions = (i for i, b in enumerate(selected) if b)
    src, old, new = records.read_bytes(), shapes.read_bytes(), masks.read_bytes()
    assert len(src) == 14*sum(selected) == 7*len(old) == 7*(len(new)//2) == 14*225684
    assert len(new) == 4*sum(selected)
    data, bits, tags = bytearray(), bytearray(), bytearray()
    counts_by_tag = [0]*len(TAGS)
    stats = {3: [0]*12, 7: [0]*12}
    seen = set()
    for i, pos in enumerate(positions):
        k = 14*i
        p = src[k]+256*src[k+1]
        assert 1 <= p <= len(cat)
        j = 3 if cat[p-1][7] else 7
        u = int.from_bytes(new[4*i:4*i+4], "little")
        assert u < 1 << len(TAGS)
        t = 0
        while u:
            v = (u & -u).bit_length()-1
            h, k0 = TAGS[v][:2]
            assert j == (3 if h == 3 else 7)
            t |= 1 << k0
            counts_by_tag[v] += 1
            u &= u-1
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
        bits.extend(t.to_bytes(2, "little"))
        tags.extend(new[4*i:4*i+4])
    for path, raw in zip(output, (data, bits, selected, tags)):
        path.write_bytes(raw)
    trace = (tuple(stats[3]), tuple(stats[7]), len(seen),
             len({cat[p-1][0] for p in seen}), len({cat[p-1][20:] for p in seen}),
             sum(selected), tuple(counts_by_tag))
    assert len(data) == 7*len(bits) == 14*sum(selected)
    assert trace == ((44664, 5558, 0, 0, 0, 5558, 0, 0, 0, 0, 0, 0),
                     (181020, 94996, 0, 0, 0, 94996, 0, 0, 0, 0, 0, 0),
                     266, 32, 56, 100554,
                     (0, 0, 0, 0, 0, 0, 0, 5558, 0, 0, 0, 0, 0, 0, 0, 0,
                      77008, 45280, 76188, 21084, 0, 0, 0)), trace
    return trace


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    path = Path(folder.name)
    out = tuple(path / ("matchmix." + t) for t in ("bin", "bits", "mask", "tags"))
    prefix = octmultisplit.projection()
    src, shapes, sel = prior.records(), prior.shapes(), prior.supports()
    exe, raw = path / "matchmix", path / "all.tags"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(prefix), str(src), str(shapes),
                 str(prior.answers()), str(raw)],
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


def tags():
    return _data()[4]


def run():
    import octmultithreefinish
    import octmultipairtags
    import octmulticoordtest
    from octmultibranches import totals
    first, second = records(), octmulticoordtest.records()
    m, n = first.read_bytes(), second.read_bytes()
    a = {m[i:i+14] for i in range(0, len(m), 14)}
    assert sum(n[i:i+14] in a for i in range(0, len(n), 14)) == 2410
    assert totals(octmultisplit.projection(), octmultithreefinish.records(),
                  octmultipairtags.records(), first, second) == (543093, 3765, 583, 468)
    print("Conductor 120. Checked common supports by coordinate and mixed moment tests.")


if __name__ == "__main__":
    run()
