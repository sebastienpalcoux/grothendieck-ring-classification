"""Conductor 120, valuation 15/2. Shifting by a quadratic unit excludes the exceptional orbit."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultishift'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], cwd=src.parent, stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines() == [
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 2 after odd tests 35840 spans 462 1872 2840',
            'orders 1781',
            'Pair 2,3, vanishing 2, residues 192, orbits 28, lifts 2',
            'Pair 2,6, vanishing 6, residues 192, orbits 24, lifts 0',
            'Pair 2,7, vanishing 2, residues 192, orbits 40, lifts 0',
        ]
    print("Conductor 120, valuation 15/2. Shifting by a quadratic unit excludes the exceptional orbit.")


if __name__ == "__main__":
    run()
