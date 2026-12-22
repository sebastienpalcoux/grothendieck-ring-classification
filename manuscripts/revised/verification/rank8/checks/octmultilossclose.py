"""The denominator-four alternative with loss, at valuation seven."""
from collections import Counter
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultilosstags
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Rows 9678 29 2038",
    "3 0 0 6560 0 0",
    "7 0 0 11520 0 0",
    "7 1 0 32832 0 0",
    "7 2 0 11520 0 0",
    "7 3 0 0 269408 324928",
    "7 6 0 31680 0 0",
    "7 8 0 0 0 1680",
]


def residual(prefix, records, masks, output, flags):
    cat = [tuple(map(int, r.split())) for r in prefix.read_text().splitlines()]
    assert len(cat) == 15159
    seen = set()
    src, mask = records.read_bytes(), masks.read_bytes()
    assert len(src) == 14*len(mask) == 14*143086
    dst, tag = bytearray(), bytearray()
    for i, b in enumerate(mask):
        assert b in (0, 2, 4, 6)
        if b == 2:
            continue
        data = src[14*i:14*i+14]
        p = data[0]+256*data[1]
        assert 0 < p <= len(cat)
        seen.add(p)
        tag.append(b&4)
        dst.extend(data)
    assert Counter(tag) == {0: 124460, 4: 15248}
    assert len(seen) == 1645
    assert len({cat[p-1][0] for p in seen}) == 259
    assert len({cat[p-1][20:] for p in seen}) == 146
    output.write_bytes(dst)
    flags.write_bytes(tag)


def verify(prefix, records, masks, bits, tags, output, flags):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/SOURCE.stem
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute(list(map(str, (exe, prefix, records, masks, bits, tags))),
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    residual(prefix, records, masks, output, flags)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name)/'lossclose.bin'
    flags = Path(folder.name)/'lossclose.flags'
    p = octmultilosstags
    verify(octmultisplit.projection(), p.records(), p.flags(), p.bits(), p.tags(), output, flags)
    assert output.stat().st_size == 14*139708
    return folder, output, flags


def records(j=0):
    assert j == 0
    return _data()[1]


def flags(j=0):
    assert j == 0
    return _data()[2]


def run():
    records()
    print("Conductor 120. No common supports with loss, 139708 signed lifts in all.")


if __name__ == "__main__":
    run()
