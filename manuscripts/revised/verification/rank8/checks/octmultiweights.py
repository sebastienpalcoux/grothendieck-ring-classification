"""Indicators and angular tests on common supports at valuation seven."""
import os
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmultitag
from octmultimirrorbound import profile
from octmultifivepairbound import check_line

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Weights 3243 389 7401 637817 637817 0",
]


def reduce_masks(catalog, signatures, output):
    masks = defaultdict(set)
    data = SOURCE.with_suffix(".txt").read_text().splitlines()
    assert len(data) == 214
    for row in data:
        cert = list(map(int, row.split()))
        check_line(cert)
        masks[tuple(cert[1:18])].add(cert[0] % 256)
    positive, allowed = defaultdict(int), defaultdict(int)
    results = signatures.read_text().splitlines()
    assert len(results) == 7401
    with output.open('w') as f:
        for row in results:
            pos, k, good, *choices = map(int, row.split())
            assert 1 <= pos <= len(catalog) and 0 <= k < 10 and good == 1
            assert len(choices) % 4 == 0
            if choices:
                positive[pos] |= 1 << k
            available = masks[profile(catalog[pos-1])]
            left = []
            for i in range(0, len(choices), 4):
                a = choices[i:i+4]
                labels = {u % 8 for u in a[:3] if u >= 0}
                assert labels and 0 not in labels
                mask = sum(1 << u for u in labels)
                if not any(mask & m == mask for m in available):
                    left.extend(a)
            if left:
                allowed[pos] |= 1 << k
                print(pos, k, *left, file=f)
    return positive, allowed


def project(prefix, records, supports, shapes, signatures, out):
    if not __debug__:
        raise SystemExit("Assertions are required")
    catalog = [list(map(int, row.split())) for row in prefix.read_text().splitlines()]
    assert len(catalog) == 15159
    dst, flags, bits, answers = out
    positive, allowed = reduce_masks(catalog, signatures, answers)
    src = records.read_bytes()
    old = supports.read_bytes()
    tags = shapes.read_bytes()
    assert len(src) == 14*len(old) == 7*len(tags) == 14*1736225
    counts = Counter()
    remaining = Counter()
    seen = set()
    data, masks, cases = bytearray(), bytearray(), bytearray()
    for i, flag in enumerate(old):
        j = 14*i
        pos = src[j] + 256*src[j+1]
        assert 1 <= pos <= len(catalog)
        tag = tags[2*i] + 256*tags[2*i+1]
        assert bool(tag) == bool(flag & 1)
        if tag:
            l = 3 if catalog[pos-1][7] else 7
            counts[l, 0] += 1
            if positive[pos] & tag:
                counts[l, 1] += 1
            tag &= allowed[pos]
            if tag:
                counts[l, 2] += 1
                if flag & 2:
                    counts[l, 3] += 1
            else:
                flag -= 1
                if not flag:
                    continue
        data.extend(src[j:j+14])
        masks.append(flag)
        cases.extend(tag.to_bytes(2, 'little'))
        seen.add(pos)
        remaining[flag] += 1
    trace = (tuple(tuple(counts[l, s] for s in range(4)) for l in (3, 7)),
             tuple(remaining[k] for k in range(4)), len(seen),
             len({catalog[i-1][0] for i in seen}),
             len({tuple(catalog[i-1][20:]) for i in seen}), len(masks))
    assert trace == (((278750, 269320, 140263, 91951), (359067, 330375, 330051, 76596)),
                     (802792, 301767, 435795, 168547), 9850, 728, 734, 1708901), trace
    assert len(data) == 14*len(masks) == 7*len(cases)
    dst.write_bytes(data)
    flags.write_bytes(masks)
    bits.write_bytes(cases)
    return trace


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe = path / "octmultiweights"
    src = octmultisplit.projection()
    signed = octmultitag.records()
    old = octmultitag.supports()
    tags = octmultitag.shapes()
    sig = path / "signatures.txt"
    out = tuple(path / ("weights." + t) for t in ("bin", "mask", "bits", "txt"))
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(tags), str(sig)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    project(src, signed, old, tags, sig, out)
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
    """Projection, shape and quadruples of three signature codes and a possible repetition bit."""
    assert j == 0
    return _data()[4]


def run():
    records()
    print("Conductor 120. Checked indicators and angular bounds on common supports.")


if __name__ == "__main__":
    run()
