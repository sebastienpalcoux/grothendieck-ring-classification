"""Two equal groups of eight on the last pair (2,3)."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairhigh
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Residues 78030 78030 67980 630 31376",
    "Global 7638 192 0",
    "Global 12804 1800 48",
    "Duality 48 13",
]


def records():
    folder = _survivors()
    return Path(folder.name)/"last.bin"


@lru_cache(maxsize=1)
def _survivors():
    from octmultipairfinaleight import records as profile
    if not __debug__:
        raise SystemExit("Assertions are required")
    folder = TemporaryDirectory()
    data = Path(profile()).read_bytes()
    assert len(data) == 108*14
    rows = [data[j:j+14] for j in range(0, len(data), 14)]
    keep = [a for a in rows if a[0]+256*a[1] == 12804]
    assert len(keep) == 60
    (Path(folder.name)/"last.bin").write_bytes(b"".join(keep))
    return folder


def run():
    from octmultipairlists import count
    import octmultipairtrace
    assert count(octmultisplit.projection(), octmultipairtrace.records(),
                 records(), False, False) == (60, 1, 1, 1)
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), octmultipairhigh.records(),
               octmultipairhigh.supports())
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"residue"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), *map(str,sources)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    records()
    print("Conductor 120. Two equal groups of eight leave thirteen lists at (2,3).")


if __name__ == "__main__":
    run()
