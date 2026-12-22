"""Check the signed lifts of the common projection at q=32 and conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
from functools import lru_cache


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Projection 2 7418 5404 905728 303925 3365530 105514 60811 57068 43354 2922448 6175556 19722',
        'q 16 unit subgroup 32768',
        'Projection 0 6484 2985 1542560 812182 31221897 529525 342500 264137 234219 25679040 66135848 114176',
    ], output


@lru_cache(maxsize=1)
def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    source = Path(__file__).resolve().with_suffix(".cc")
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultilow"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(source), "-o", str(exe)], check=True)
    result = execute([str(exe), str(Path(folder.name) / "orders")],
                     cwd=source.parent, text=True, stdout=PIPE, check=True)
    check(result.stdout)
    for j,count in ((2,43354),(0,234219)):
        with (Path(folder.name) / f"orders{j}.txt").open() as f:
            assert sum(1 for _ in f) == count
    return folder


def records(j):
    assert j in (0, 2)
    return Path(verify().name) / f"orders{j}.txt"


def run():
    verify()
    print("Conductor 120 at q=32. Checked both lists of signed lifts.")


if __name__ == "__main__":
    run()
