"""Odd blocks and exact angular tests at valuation seven."""
import os
from collections import defaultdict, Counter
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmultimirrorbound
import octmultidual
from octmultifivepairbound import check_line
from octmultiregular import check_row

SOURCE = Path(__file__).resolve().with_suffix('.cc')
COUNTS = [
    'unit classes 32768 with odd projections 32768 reduction at eight 512',
    'Codes 14 21 24 3 1 0 0 0 4',
]


def certificates():
    old = octmultimirrorbound.bounds()
    allowed = set()
    cover = defaultdict(set)
    seen = [0, 0]
    for line in SOURCE.with_suffix('.txt').read_text().splitlines():
        kind, *row = map(int, line.split())
        seen[kind] += 1
        if kind == 0:
            check_row(row)
            tag, split, no3 = row[:3]
            assert no3 in (0, 1)
            pr = tuple(v*8 for v in row[3:20])
            allowed.add((pr, tag, split, no3))
        else:
            assert kind == 1
            check_line(row)
            pr = tuple(row[1:18])
            cover[pr].add(row[0] % 256)
    assert seen == [64, 7]
    # A mixed pair requires a single certificate covering both
    # signatures, so keep the individual masks of the earlier test.
    lines = Path(octmultimirrorbound.__file__).with_suffix('.txt').read_text()
    for line in lines.splitlines():
        tag, *row = map(int, line.split())
        pr = tuple(row[:17])
        assert old[pr] & (tag % 256) == tag % 256
        cover[pr].add(tag % 256)
    return allowed, cover


def project(catalog, signed, flags, groups, code, dst, out):
    if not __debug__:
        raise SystemExit("Assertions are required")
    allowed, cover = certificates()
    src, bits = signed.read_bytes(), flags.read_bytes()
    pair, info = groups.read_bytes(), code.read_bytes()
    lines = [list(map(int, row.split())) for row in catalog.read_text().splitlines()]
    assert len(info) == len(lines) == 15159
    assert len(src) == 14*len(bits) == 14*len(pair) == 14*2920823

    @lru_cache(maxsize=None)
    def test(pos, bit, choice):
        pr = octmultimirrorbound.profile(lines[pos])
        h = sum(1 << k for k in range(4) if lines[pos][6+k])
        s = info[pos]
        split = s//2 if s >= 4 else 0
        k = bit.bit_length() - 1
        assert (bit & 1) == bool(choice)
        if split:
            assert (h, split) in ((5, 4), (10, 2))
            assert (pr, 0, split, 0) in allowed
            return h, 0
        assert h in (3, 9)
        if k:
            assert s & 2
            if (pr, 0, 0, 1) in allowed or (pr, k, 0, 1) in allowed:
                k = 0
        if choice:
            assert h == 3
            if (pr, 0, 0, s & 1) in allowed or any((m & 48) == 48 for m in cover[pr]):
                choice = 0
            for l in (4, 5):
                if (pr, l, 0, s & 1) in allowed or any(m >> l & 1 for m in cover[pr]):
                    choice &= ~(1 << (l-4))
        return h, choice + 8*k

    count = Counter()
    kept, mask = bytearray(), bytearray()
    seen = set()
    for j, b in enumerate(bits):
        base = 14*j
        p = src[base] + 256*src[base+1] - 1
        assert 0 <= p < len(lines)
        v = 0
        if b:
            h, v = test(p, b, pair[j])
            count[h, v] += 1
            if not v:
                continue
        kept.extend(src[base:base+14])
        mask.append(v)
        seen.add(p)
    report = (dict(count), len(seen), len({lines[p][0] for p in seen}),
              len({tuple(lines[p][20:]) for p in seen}), len(mask))
    assert report == ({(3, 0): 171168, (3, 5): 11568, (5, 0): 45648,
                       (9, 0): 23296, (9, 8): 560, (10, 0): 51840},
                      13012, 741, 974, 2628871), report
    assert len(kept) == 14*len(mask)
    dst.write_bytes(kept)
    out.write_bytes(mask)
    return report


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "code"
    info = exe.with_suffix('.dat')
    dst = exe.with_suffix('.bin')
    out = exe.with_suffix('.mask')
    src = octmultisplit.projection()
    signed = octmultimirrorbound.records()
    flags = octmultimirrorbound.supports()
    groups = octmultidual.choices()
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(flags), str(info)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    project(src, signed, flags, groups, info, dst, out)
    return folder, dst, out


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    records()
    print("Conductor 120. Checked the block and angular reductions at valuation seven.")


if __name__ == "__main__":
    run()
