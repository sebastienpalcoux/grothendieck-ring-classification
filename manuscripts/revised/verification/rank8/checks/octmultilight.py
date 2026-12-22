"""Additional real tests on the two lists at q = 32."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultilow

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = {0: "Power 0 2903 2064 1340 81166 47980930",
          2: "Power 2 549 400 1728 14670 4754081"}


@lru_cache(maxsize=1)
def _build():
    if not __debug__:
        raise SystemExit("Assertions are required")
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultilight"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    return folder, exe


@lru_cache(maxsize=2)
def records(j):
    """Return the verified remaining records for the indicated valuation."""
    assert j in COUNTS
    src = octmultilow.records(j)
    folder, exe = _build()
    dst = Path(folder.name) / f"light{j}.txt"
    p = execute([str(exe), str(j), str(src), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    assert p.stdout.strip() == COUNTS[j], p.stdout
    return dst


def run():
    for j in (2, 0):
        records(j)
    print("Conductor 120 at q=32. Checked the additional real bounds.")


if __name__ == "__main__":
    run()
