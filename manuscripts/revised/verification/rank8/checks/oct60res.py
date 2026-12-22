"""Weighted rotation residues in class 1670, conductor 60."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60gram import inputs

source = Path(__file__).resolve()
expected = [
    (5, 285, 56, 0),
    (6, 216, 46, 0),
    (11, 166, 46, 0),
    (45, 400, 264, 0),
    (59, 969, 181, 181),  # exact cost test omitted
    (65, 128, 48, 0),
]


def run():
    if not __debug__:
        raise SystemExit("Use Python without -O or PYTHONOPTIMIZE")
    text = inputs()
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "oct60res"
        execute([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                 str(source.with_suffix(".cc")), "-o", str(exe)], check=True)
        out = execute([str(exe)], input=text, text=True, stdout=PIPE, check=True)
    assert [tuple(map(int, line.split())) for line in out.stdout.splitlines()] == expected
    print("Conductor 60, class 1670. Only order 59, at most 181 tuples.")


if __name__=="__main__":
    run()
