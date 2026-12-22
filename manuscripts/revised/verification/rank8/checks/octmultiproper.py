"""Check proper supports at saturation of the first coefficient at eight."""
import os
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmultiscale

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Proper 73456 15378 22 178",
]


def project(prefix, records, supports, shapes, out):
    if not __debug__:
        raise SystemExit("Assertions are required")
    catalog = [list(map(int, row.split())) for row in prefix.read_text().splitlines()]
    assert len(catalog) == 15159
    cuts = defaultdict(set)
    rows = SOURCE.with_suffix(".txt").read_text().splitlines()
    assert len(rows) == 68
    for line in rows:
        row = list(map(int, line.split()))
        assert row[0] == 1
        p, s, half = octmultiscale.proof(row)
        assert not half and s in ((4, 5, -1), (5, 5, -1))
        cuts[p].add(s)
    assert len(cuts) == 34 and all(len(s) == 2 for s in cuts.values())
    marked = set()
    for pos, row in enumerate(catalog, 1):
        a = row[3:20]
        if not any(a[t] for t in (0, 1, 2, 7)) and a[3:7] == [32768, 32768, 0, 0]:
            if a[10] == -32768 and octmultiscale.profile(row) in cuts:
                marked.add(pos)
    src, flags, tags = records.read_bytes(), supports.read_bytes(), shapes.read_bytes()
    assert len(src) == 14*len(flags) == 7*len(tags) == 14*1661190
    dst, bits, via = (bytearray() for _ in range(3))
    seen, counts = set(), Counter()
    for i, k in enumerate(flags):
        z = 14*i
        p = src[z] + 256*src[z+1]
        assert 1 <= p <= len(catalog)
        if k & 2 and p in marked:
            counts['removed'] += 1
            if k == 2:
                continue
            k = 1
        seen.add(p)
        dst.extend(src[z:z+14])
        bits.append(k)
        via.extend(tags[2*i:2*i+2])
        counts[k] += 1
    trace = (counts['removed'], tuple(counts[k] for k in range(4)),
             len(seen), len({catalog[i-1][0] for i in seen}),
             len({tuple(catalog[i-1][20:]) for i in seen}), len(bits))
    assert trace == (69088, (802792, 258616, 404870, 130384), 9208, 726, 721, 1596662), trace
    assert len(dst) == 14*len(bits) == 7*len(via)
    for path, data in zip(out, (dst, bits, via)):
        path.write_bytes(data)
    return trace


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe = path / "octmultiproper"
    prefix = octmultisplit.projection()
    src, flags, tags = octmultiscale.records(), octmultiscale.supports(), octmultiscale.shapes()
    out = tuple(path / ("proper." + t) for t in ("bin", "mask", "bits"))
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(prefix), str(src), str(flags)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    project(prefix, src, flags, tags, out)
    return folder, *out


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def shapes(j=0):
    assert j == 0
    return _data()[3]


def answers(j=0):
    return octmultiscale.answers(j)


def run():
    records()
    print("Conductor 120. Checked the proper supports at saturation.")


if __name__ == "__main__":
    run()
