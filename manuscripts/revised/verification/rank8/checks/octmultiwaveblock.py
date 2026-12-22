"""The common geometric block and the two signs at conductor 24."""
from collections import Counter
from functools import lru_cache
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

import octmultiwavepeak, octmultiwaverows, octmultiwavefull
import octmultiwavepeakbound, octmultiwaverowsbound, octmultisparse

SOURCE = Path(__file__).resolve().with_suffix(".cc")


def check(output, source, dst):
    head, marker, rest = output.partition("Projected ")
    rows, full, last = rest.partition("Full ")
    orbit, block, tail = last.partition("At three ")
    octmultiwavepeak.check(head)
    octmultiwaverows.check(marker + rows)
    octmultiwavefull.check(full + orbit)
    assert (block + tail).splitlines() == [
        'At three 4 57816 25248 22560 108',
        'At three 6 10800 5280 4320 0',
        'At three 8 15516 7848 5688 0',
        'Block 32568 24 21',
    ], tail
    total, count = Counter(), Counter()
    orders, lattices = set(), set()
    with open(source) as data, open(dst, "w") as keep:
        for line in data:
            record = tuple(map(int, line.split()))
            assert len(record) == 1 + 68 + 64
            spec = record[1:69]
            h, x, y = spec[42], spec[64], spec[57]
            assert h in (4*4096, 6*4096, 8*4096)
            assert spec[62] == spec[63] == 0  # X_8 and X_40
            assert abs(x) == 16384 and abs(y) in (0, 32768)
            total[h//4096] += 1
            if x*y <= 0:
                count[h//4096] += 1
                orders.add(record[0])
                lattices.add(record[69:])
                keep.write(line)
    assert total == {4:22560, 6:4320, 8:5688}
    assert count == {4:15168, 6:2880, 8:3816}
    assert (len(orders), len(lattices)) == (24, 21)


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    octmultiwavepeakbound.verify()
    octmultiwaverowsbound.verify()
    src = octmultisparse.records(2)
    folder = TemporaryDirectory()
    exe = Path(folder.name) / SOURCE.stem
    raw = Path(folder.name) / "block.txt"
    dst = Path(folder.name) / "signed.txt"
    execute([os.environ.get("CXX","c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(raw)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    check(p.stdout, raw, dst)
    return folder, dst


def records():
    return _data()[1]


def run():
    records()
    print("Conductor 120. At 24 and 120 the block and sign tests leave 21864 assignments on 24 orders.")


if __name__ == "__main__":
    run()
