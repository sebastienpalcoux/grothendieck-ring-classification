"""The last triple without the first three losses."""
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import os
from subprocess import PIPE, run as execute

import octmultisevenlastx
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Triple 12 lattices 1 remain 6516",
]


def verify(prefix, source, dest):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultisevenforty"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        result = execute([str(exe), str(prefix), str(source), str(dest)],
                         cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert result.stdout.splitlines() == COUNTS, result.stdout
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    data = dest.read_bytes()
    assert len(data) == 6516*14
    ids = {data[j]+256*data[j+1]-1 for j in range(0, len(data), 14)}
    assert len(ids) == 42 and all(0 <= i < len(table) for i in ids)
    assert len({table[i][0] for i in ids}) == 30
    assert len({table[i][20:] for i in ids}) == 27


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/"forty7.bin"
    verify(octmultisplit.projection(), octmultisevenlastx.records(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultiquarterthird
    import octmultipairtransport
    assert totals(octmultisplit.projection(), records(),
                  octmultiquarterthird.records(), octmultipairtransport.records()) == (19286, 143, 63, 61)
    print("Conductor 120. Primitive phases at forty exclude 12 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
