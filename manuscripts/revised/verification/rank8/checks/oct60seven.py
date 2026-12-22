"""Local order reduction in class 1670, conductor 60."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60gram import inputs

source = Path(__file__).resolve()
# Order, residues, possible missing modes, row pairs, filtered pairs,
# tuples, induction test, projection test, partial mass for an even mode.
expected = [
    (4, 512, 3, 4090, 920, 2454, 822, 512, 20),
    (5, 512, 3, 2985, 1215, 1116, 542, 354, 18),
    (6, 512, 0, 2128, 744, 966, 448, 216, 18),
    (7, 512, 0, 2002, 782, 0, 0, 0, 0),
    (9, 1024, 3, 2002, 772, 0, 0, 0, 0),
    (11, 1024, 3, 2128, 658, 1216, 452, 292, 16),
    (45, 1024, 3, 1896, 670, 878, 792, 628, 0),
    (59, 1024, 3, 4797, 1613, 5028, 2728, 1707, 54),
    (65, 1024, 3, 2040, 658, 520, 424, 284, 0),
]


def run():
    if not __debug__:
        raise SystemExit("Use Python without -O or PYTHONOPTIMIZE")
    text = inputs()
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "oct60seven"
        execute([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                 str(source.with_suffix(".cc")), "-o", str(exe)], check=True)
        out = execute([str(exe)], input=text, text=True, stdout=PIPE, check=True)
    assert [tuple(map(int, line.split())) for line in out.stdout.splitlines()] == expected
    print("Conductor 60, class 1670. Seven of 73 orders, 3993 tuples, 126 with partial even mass.")


if __name__=="__main__":
    run()
