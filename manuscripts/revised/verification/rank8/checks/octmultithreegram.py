"""Joint rotation tests for three half masses at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultithreehalf
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Groups 7 5340 3898 2448 1450 0 12492",
    "Groups 11 58544 23988 0 14468 9520 471586",
    "Groups 13 26336 11268 6720 0 4548 43876",
    "Remaining 246848 2382 358 251",
]


def verify(projections, records, output, pairs):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultithreegram"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(output), str(pairs)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "threegram.bin"
    pairs = Path(folder.name) / "threegram.rows"
    verify(octmultisplit.projection(), octmultithreehalf.records(), output, pairs)
    assert output.stat().st_size == 14*246848
    assert pairs.stat().st_size == 2*246848 + 35*527954
    return folder, output, pairs


def records(j=0):
    assert j == 0
    return _data()[1]


def pairs(j=0):
    assert j == 0
    return _data()[2]


def run():
    import octmultipairrows
    import octmultimatchgram
    import octmultibalance
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), records(), octmultipairrows.records(),
                  octmultimatchgram.records(), octmultibalance.records()) == (779128, 5080, 648, 531)
    print("Conductor 120. Three half masses force two groups of four.")


if __name__ == "__main__":
    run()
