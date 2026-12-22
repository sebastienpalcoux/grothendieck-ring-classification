"""First support of a nonintegral pair with companion seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiintegralpair
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Half rows 4 18 4",
]


def verify(projections, records, output):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultihalfrow"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(output)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "residual.bin"
    source = octmultiintegralpair.records()
    verify(octmultisplit.projection(), source, output)
    data = source.read_bytes()
    assert len(data) == 14*72
    assert output.stat().st_size == 14*18
    rows = iter(data[i:i+14] for i in range(0, len(data), 14))
    kept = output.read_bytes()
    assert all(kept[i:i+14] in rows for i in range(0, len(kept), 14))
    return folder, output


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    _data()
    print("Conductor 120. The nonintegral pair has groups of four, eight and eight.")


if __name__ == "__main__":
    run()
