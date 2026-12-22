"""First moment tests on the two lists at q = 32."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultilight

SOURCE = Path(__file__).resolve().with_suffix(".cc")
START = "unit classes 32768 with odd projections 32768 reduction at eight 512"
COUNTS = {
    2: [START, "Lattices 2 0 1680 13583 4613105",
        "Lattices 2 1 59 457 53180", "Lattices 2 2 12 62 8176",
        "Lattices 2 3 56 568 79620",
        "After moments 2 1807 1679 14151 4692725"],
    0: [START, "Lattices 0 0 1047 52619 30203266",
        "Lattices 0 1 240 11672 12950980", "Lattices 0 2 37 11449 2913576",
        "Lattices 0 3 48 5426 1913108",
        "After moments 0 1372 1105 58045 32116374"],
}


@lru_cache(maxsize=1)
def _build():
    if not __debug__:
        raise SystemExit("Assertions are required")
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultisparse"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    return folder, exe


@lru_cache(maxsize=2)
def records(j):
    """Return the verified remaining records for the indicated valuation."""
    assert j in COUNTS
    src = octmultilight.records(j)
    folder, exe = _build()
    dst = Path(folder.name) / f"sparse{j}.txt"
    p = execute([str(exe), str(j), str(src), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS[j], p.stdout
    return dst


def run():
    for j in (2, 0):
        records(j)
    print("Conductor 120 at q=32. Checked the moment tests at order sixteen.")


if __name__ == "__main__":
    run()
