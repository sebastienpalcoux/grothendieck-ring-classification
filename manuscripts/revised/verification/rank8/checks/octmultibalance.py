"""A radical coordinate and indicators on proper supports."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiadjoint
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Balance 51 283 716",
    "Companion 3 0 132 0 1928 16370 13944 19056 3684",
    "Companion 6 0 36 2544 0 0 0 0 4320",
    "Companion 7 792 109 6718 128 0 0 0 46216",
    "Second 106438 619 58 90",
]


def verify(projections, records, output):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultibalance"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(output)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "bal.bin"
    verify(octmultisplit.projection(), octmultiadjoint.records(), output)
    assert output.stat().st_size == 14*106438
    assert len(Path(str(output)+".txt").read_text().splitlines()) == 716
    return folder, output


def records(j=0):
    assert j == 0
    return _data()[1]


def groups():
    return Path(str(records())+".txt")


def run():
    import octmultithreehalf
    import octmultipairrows
    import octmultimatchgram
    from octmultibranches import totals
    first, second = octmultimatchgram.records(), records()
    m, n = first.read_bytes(), second.read_bytes()
    a = {m[i:i+14] for i in range(0, len(m), 14)}
    assert sum(n[i:i+14] in a for i in range(0, len(n), 14)) == 45596
    assert totals(octmultisplit.projection(), octmultithreehalf.records(),
                  octmultipairrows.records(), first, second) == (830194, 5412, 659, 531)
    print("Conductor 120. Checked radical sums and indicators on the first support.")


if __name__ == "__main__":
    run()
