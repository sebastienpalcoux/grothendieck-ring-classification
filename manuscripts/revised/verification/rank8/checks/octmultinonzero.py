"""Nonzero vacuum coefficients at conductor 120 and valuation 13/2."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
from functools import lru_cache


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Orders 7418 5404',
        'Binary label 1 residues 3072 orbits 400 lifts 26900 13458 4 0',
        'Binary label 2 residues 3840 orbits 496 lifts 201794 20168 0 0',
        'Binary label 6 residues 2304 orbits 308 lifts 6 0 0 0',
        'Binary label 7 residues 2816 orbits 360 lifts 80832 6 6 0',
        'Binary label 4 residues 1920 orbits 304 lifts 120972 60488 0 0',
        'Binary label 5 residues 2560 orbits 328 lifts 67218 33608 0 0',
        'Binary label 3 residues 5376 orbits 680 lifts 242078 60492 2 2',
    ]


@lru_cache(maxsize=1)
def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    source = Path(__file__).resolve().with_suffix(".cc")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultinonzero"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(source), "-o", str(exe)], check=True)
        result = execute([str(exe)], cwd=source.parent, text=True,
                         stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print("Conductor 120, valuation 13/2. Nonzero vacuum coefficients at 8, 12, 40 and 120.")


if __name__ == "__main__":
    run()
