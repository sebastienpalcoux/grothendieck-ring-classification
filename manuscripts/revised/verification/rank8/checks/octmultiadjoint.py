"""The adjoint at the second rotation on proper supports."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipartial
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Adjoint 90 616",
    "Companion 3 0 309 12764 42116 54982",
    "Companion 6 0 78 2696 7024 6864",
    "Companion 7 792 223 27348 113202 53062",
    "Second 115700 779 88 130",
]


def verify(projections, records, output):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultiadjoint"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(output)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "adj.bin"
    verify(octmultisplit.projection(), octmultipartial.records(), output)
    assert output.stat().st_size == 14*115700
    return folder, output


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    import octmultithreehalf
    import octmultipairorbit
    import octmultimatchangle
    from octmultibranches import totals
    first = octmultimatchangle.records()
    second = records()
    m, n = first.read_bytes(), second.read_bytes()
    a = {m[i:i+14] for i in range(0, len(m), 14)}
    assert sum(n[i:i+14] in a for i in range(0, len(n), 14)) == 47548
    assert totals(octmultisplit.projection(), octmultithreehalf.records(),
                  octmultipairorbit.records(), first, second) == (958775, 6358, 687, 620)
    print("Conductor 120. Checked the adjoint at the second rotation.")


if __name__ == "__main__":
    run()
