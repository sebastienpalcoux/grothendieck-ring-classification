"""The four nonzero primitive masses at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmultitwins

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Parity trials 54068 3092904",
    "Binary 0 0 0 0 0 0 10940 10940",
    "Binary 3 3488 2016 772 708 1576 0 5372",
    "Binary 6 0 0 156 156 216 0 216",
    "Binary 7 0 0 0 0 3164 0 3164",
    "Four modes 19692 357 132 57",
]


def verify(prefix, source, dst, flags):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultifourmodes"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(source), str(dst), str(flags)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
        assert dst.stat().st_size == 19692*14 and flags.stat().st_size == 19692


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    records = Path(folder.name)/"four.bin"
    bits = Path(folder.name)/"four.mask"
    verify(octmultisplit.projection(), octmultitwins.records(), records, bits)
    return folder, records, bits


def records(j=0):
    assert j == 0
    return _data()[1]


def flags():
    return _data()[2]


def complement(catalog, source, subset, dst):
    table = [tuple(map(int, row.split())) for row in catalog.read_text().splitlines()]
    data = source.read_bytes()
    assert len(data) == 121024*14
    out = bytearray()
    four = set()
    for j in range(0, len(data), 14):
        rec = data[j:j+14]
        k = rec[0]+256*rec[1]-1
        assert 0 <= k < len(table)
        if all(table[k][6:10]):
            four.add(rec)
        else:
            out.extend(rec)
    assert len(four) == 62704 and len(out) == 58320*14
    d = subset.read_bytes()
    keep = {d[i:i+14] for i in range(0, len(d), 14)}
    assert len(keep) == 19692 and keep <= four
    dst.write_bytes(out)


@lru_cache(maxsize=1)
def other():
    folder, path, _ = _data()
    dst = Path(folder.name)/"other.bin"
    complement(octmultisplit.projection(), octmultitwins.records(), path, dst)
    return dst


def run():
    from octmultibranches import totals
    import octmultipairpeak
    import octmultipairedshift
    n = totals(octmultisplit.projection(), records(), other(),
               octmultipairpeak.records(), octmultipairedshift.records())
    assert n == (90300, 1293, 218, 153)
    print("Conductor 120. Four active modes leave 19692 signed lifts.")


if __name__ == "__main__":
    run()
