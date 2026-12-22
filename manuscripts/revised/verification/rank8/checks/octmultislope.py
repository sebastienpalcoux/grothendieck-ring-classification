"""Conductor 120, valuation 15/2. The common regular signed orbit is excluded for the four pairs."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultislope'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], cwd=src.parent, stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines() == [
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 2 after odd tests 35840 spans 462 1872 2840',
            'orders 1781',
            'Order 1120 targets 128',
            'Order 1145 targets 64',
            'Order 1147 targets 64',
            'Order 1149 targets 64',
            'Order 1151 targets 64',
            'Modes 2,3 witness 1 targets 64 lifts 15360 46080 1661952 842496 221072 259792 3146208 3897456 2237536 232512 80 128 0',
            'Modes 2,3 witness 2 targets 64 lifts 15360 46080 1661952 842496 221072 259792 3146208 3897456 2237536 232512 80 128 0',
            'Modes 2,3 witness 3 targets 64 lifts 15360 46080 1668096 893184 227424 327904 3902432 4589360 2551808 292032 64 144 0',
            'Modes 2,6 witness 1 targets 64 lifts 15360 138240 4961280 2600448 540416 0 0 0 0 0 0 0 0',
            'Modes 2,6 witness 2 targets 64 lifts 15360 138240 4961280 2600448 540416 0 0 0 0 0 0 0 0',
            'Modes 2,6 witness 3 targets 64 lifts 15360 138240 4961280 2679040 676272 0 0 0 0 0 0 0 0',
            'Modes 2,6 witness 4 targets 128 lifts 30720 276480 1459200 717312 183744 189440 2288144 2748608 1487824 147680 112 184 0',
            'Modes 2,7 witness 4 targets 128 lifts 24576 73728 2826240 1675008 461968 763536 9302368 11697312 11267264 1038496 456 704 0',
        ]
    print("Conductor 120, valuation 15/2. The common regular signed orbit is excluded for the four pairs.")


if __name__ == "__main__":
    run()
