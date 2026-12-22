"""Final coordinate test on three half masses at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultithreegram
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "Stabilizer 1 14 2752 448 0",
    "Stabilizer 6 21 3322 10752 2688",
    "Stabilizer 7 14 3684 3584 0",
    "Off 0 8 4",
    "Off 1 48 16",
    "Remaining 207694 1926 336 250",
]


def verify(projections, records, pairs, output):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultithreefinish"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(pairs), str(output)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "threefinish.bin"
    verify(octmultisplit.projection(), octmultithreegram.records(),
           octmultithreegram.pairs(), output)
    assert output.stat().st_size == 14*207694
    return folder, output


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    import octmultipairtags
    import octmultimatchgram
    import octmulticoordtest
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), records(), octmultipairtags.records(),
                  octmultimatchgram.records(), octmulticoordtest.records()) == (646153, 4029, 584, 476)
    print("Conductor 120. No three half masses at valuation seven.")


if __name__ == "__main__":
    run()
