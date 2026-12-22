"""Mixed moments on the first support at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmulticoordtest
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Scalar 20 125",
    "Tests 0 36976",
    "Tests 3 16042",
    "Tests 16 2848",
    "Second 18890 198 31 38",
]


def verify(projections, records, mask, output, marks):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultiscalar"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(mask), str(output), str(marks)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "scalar.bin"
    marks = Path(folder.name) / "scalar.mask"
    verify(octmultisplit.projection(), octmulticoordtest.records(),
           octmulticoordtest.supports(), output, marks)
    assert output.stat().st_size == 14*18890
    assert marks.stat().st_size == 18890
    return folder, output, marks


def records(j=0):
    assert j == 0
    return _data()[1]


def supports():
    return _data()[2]


def run():
    import octmultithreefinish
    import octmultipairtags
    import octmultimatchmix
    from octmultibranches import totals
    first, second = octmultimatchmix.records(), records()
    m, n = first.read_bytes(), second.read_bytes()
    a = {m[i:i+14] for i in range(0, len(m), 14)}
    assert sum(n[i:i+14] in a for i in range(0, len(n), 14)) == 764
    assert totals(octmultisplit.projection(), octmultithreefinish.records(),
                  octmultipairtags.records(), first, second) == (507763, 3635, 583, 459)
    print("Conductor 120. Checked mixed moments on the first support.")


if __name__ == "__main__":
    run()
