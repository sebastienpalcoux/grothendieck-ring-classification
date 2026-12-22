"""Remaining first minimum for two half masses at eight and sixty."""
from pathlib import Path
from tempfile import TemporaryDirectory
from functools import lru_cache
import os
from subprocess import run as execute, PIPE
import octmultihalfpair


SOURCE = Path(__file__).resolve().with_suffix(".cc")


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Reduction 16432 240 248 8',
        'Cases 7888 5536',
        'Left 2908 96 45 27',
    ], output


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultihalfpair.records()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / SOURCE.stem
    dst = Path(folder.name) / "signed.txt"
    execute([os.environ.get("CXX","c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    check(p.stdout)
    with dst.open() as data:
        assert sum(1 for line in data)==2908
    return folder, dst


def records():
    return _data()[1]


def run():
    records()
    print("Conductor 120. The remaining first minimum at eight and sixty leaves at most 488 signed lifts.")


if __name__ == "__main__":
    run()
