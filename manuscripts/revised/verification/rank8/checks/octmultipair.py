"""Two supports for equal masses at conductor 120, valuation 15/2."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultipair'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], cwd=src.parent, stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines() == [
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 2 after odd tests 35840 spans 462 1872 2840',
            'orders 1781',
            '1120 8586 713 593 1734300',
            '1120 pair 23 vac 6680',
            ' k0 count 41568 masks [123,2345,] [2345,2345,] [2345,2367,] [23,23,2345,]',
            ' k2 count 576 masks [23,24,]',
            '1120 pair 26 vac 4644',
            ' k0 count 0 masks',
            ' k2 count 320 masks [24,26,]',
            '1120 pair 27 vac 8712',
            ' k0 count 0 masks',
            ' k2 count 320 masks [24,27,]',
            '1120 pair 37 vac 640',
            ' k0 count 0 masks',
            ' k2 count 0 masks',
            '1145 3541 349 293 528816',
            '1145 pair 23 vac 7610',
            ' k0 count 30048 masks [123,2345,] [2345,2345,] [2345,2367,] [23,23,2345,]',
            ' k2 count 576 masks [23,24,]',
            '1145 pair 26 vac 5076',
            ' k0 count 0 masks',
            ' k2 count 320 masks [24,26,]',
            '1145 pair 27 vac 7866',
            ' k0 count 16520 masks [1247,1247,] [1247,257,] [1247,2367,] [27,27,1247,]',
            ' k2 count 576 masks [24,27,]',
            '1145 pair 37 vac 800',
            ' k0 count 0 masks',
            ' k2 count 0 masks',
            '1147 3541 349 292 487976',
            '1147 pair 23 vac 7240',
            ' k0 count 30048 masks [123,2345,] [2345,2345,] [2345,2367,] [23,23,2345,]',
            ' k2 count 576 masks [23,24,]',
            '1147 pair 26 vac 4824',
            ' k0 count 0 masks',
            ' k2 count 320 masks [24,26,]',
            '1147 pair 27 vac 7416',
            ' k0 count 16520 masks [1247,1247,] [1247,257,] [1247,2367,] [27,27,1247,]',
            ' k2 count 576 masks [24,27,]',
            '1147 pair 37 vac 640',
            ' k0 count 0 masks',
            ' k2 count 0 masks',
            '1149 3712 496 284 345328',
            '1149 pair 23 vac 7388',
            ' k0 count 30048 masks [123,2345,] [2345,2345,] [2345,2367,] [23,23,2345,]',
            ' k2 count 576 masks [23,24,]',
            '1149 pair 26 vac 680',
            ' k0 count 0 masks',
            ' k2 count 64 masks [24,26,]',
            '1149 pair 27 vac 7616',
            ' k0 count 16520 masks [1247,1247,] [1247,257,] [1247,2367,] [27,27,1247,]',
            ' k2 count 576 masks [24,27,]',
            '1149 pair 37 vac 704',
            ' k0 count 0 masks',
            ' k2 count 0 masks',
            '1151 3712 496 284 347436',
            '1151 pair 23 vac 7462',
            ' k0 count 30048 masks [123,2345,] [2345,2345,] [2345,2367,] [23,23,2345,]',
            ' k2 count 576 masks [23,24,]',
            '1151 pair 26 vac 670',
            ' k0 count 0 masks',
            ' k2 count 64 masks [24,26,]',
            '1151 pair 27 vac 7666',
            ' k0 count 16520 masks [1247,1247,] [1247,257,] [1247,2367,] [27,27,1247,]',
            ' k2 count 576 masks [24,27,]',
            '1151 pair 37 vac 736',
            ' k0 count 0 masks',
            ' k2 count 0 masks',
        ]
    print("Conductor 120, valuation 15/2. Two equal primitive masses require two orbits of size four.")


if __name__ == "__main__":
    run()
