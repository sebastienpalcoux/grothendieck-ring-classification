"""Test the signs and primitive twist masses at conductor 120 and valuation 15/2."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultispectral'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], cwd=src.parent, stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines() == [
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 2 after odd tests 35840 spans 462 1872 2840',
            'orders 1781',
            '225 0 0 0 0',
            '241 128 3 0 0',
            '1120 8586 713 593 1734300',
            '1145 3541 349 293 528816',
            '1147 3541 349 292 487976',
            '1149 3712 496 284 345328',
            '1151 3712 496 284 347436',
            '1195 17548 1256 0 0',
            '1197 17548 1256 0 0',
        ]
    print("Conductor 120, valuation 15/2. Five possible orders, seven equal signs and dyadic twist order sixteen.")


if __name__ == "__main__":
    run()
