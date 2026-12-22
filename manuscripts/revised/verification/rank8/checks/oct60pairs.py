"""Rotation and local character tests in the square classes 1201 and 1224."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60gram import inputs

source = Path(__file__).resolve()
# h, order index, twelve successive counts, off-induction rows,
# orbit divisibility tests and residues on one phase.
# For the remaining order the 64 entries of its basis follow the index.
expected = [
    (16, 0, 3960, 128, 512, 136, 136, 136, 72, 0, 0, 0, 0, 72, 0, 0, 0),
    (16, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (16, 2, 3040, 80, 832, 112, 208, 148, 16, 16, 0, 0, 16, 0, 701, 0, 15),
    (16, 3, 4600, 1164, 16192, 136, 136, 136, 72, 0, 0, 0, 0, 72, 0, 0, 0),
    (16, 4, 1024, 980, 23424, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (16, 5, 1024, 748, 5184, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (16, 6, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (16, 7, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (20, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (20, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (20, 2, 140544, 2272, 259808, 6616, 62584, 28072, 688, 688, 48, 256, 384, 0, 11339, 206848, 15),
    (20, 3, 57344, 40860, 5465152, 108672, 1864704, 371680, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (20, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 11, 0, 2, 0, 0, 1, 2, 10, 5, 25, 30, 0, 0, 0, 4, 0, 10, 0, 28, 0, 0, 0, 0, 16, 0, 16, 16, 0, 0, 0, 0, 0, 16, 0, 0, 0, 0, 0, 0, 0, 0, 32, 0, 0, 0, 0, 0, 0, 0, 0, 32),
    (20, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (20, 6, 292176, 5216, 637600, 9960, 74504, 35736, 9592, 144, 144, 0, 0, 9448, 0, 0, 0),
    (20, 7, 140544, 1792, 233120, 3688, 18088, 7968, 256, 256, 0, 256, 0, 0, 10205, 5216, 0),
]


def run():
    if not __debug__:
        raise SystemExit("Use Python without -O or PYTHONOPTIMIZE")
    text = inputs()
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "oct60pairs"
        execute([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                 str(source.with_suffix(".cc")), "-o", str(exe)], check=True)
        out = execute([str(exe)], input=text, text=True, stdout=PIPE, check=True)
    assert [tuple(map(int, line.split())) for line in out.stdout.splitlines()] == expected
    print("Conductor 60, classes 1201 and 1224. No order at h=16 and at most one at h=20.")


if __name__ == "__main__":
    run()
