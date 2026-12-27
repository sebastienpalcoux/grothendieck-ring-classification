"""Missing phase-one masses in class 1670, conductor 60."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60gram import inputs

source = Path(__file__).resolve()
expected = [
    (4, 512, 56, 0),
    (5, 69, 0, 0),
    (11, 126, 0, 0),
    (45, 228, 0, 0),
    (59, 738, 0, 0),
    (65, 156, 0, 0),
]


def run():
    if not __debug__:
        raise SystemExit("Use Python without -O or PYTHONOPTIMIZE")
    text = inputs()
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "oct60nonzero"
        execute([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                 str(source.with_suffix(".cc")), "-o", str(exe)], check=True)
        out = execute([str(exe)], input=text, text=True, stdout=PIPE, check=True)
    assert [tuple(map(int, line.split())) for line in out.stdout.splitlines()] == expected
    print("Conductor 60, class 1670. Positive phase-one masses. At most six orders, 2164 tuples.")


if __name__=="__main__":
    run()
