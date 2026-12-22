"""Test intersection with the vacuum block at three at conductor 120, valuation 15/2."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmulticross'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], cwd=src.parent, stdout=PIPE, check=True, text=True)
        assert [t.rstrip() for t in result.stdout.splitlines()] == [
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 2 after odd tests 35840 spans 462 1872 2840',
            'orders 1781',
            '1120 8586 713 593 1734300',
            '1145 3541 349 293 528816',
            '1147 3541 349 292 487976',
            '1149 3712 496 284 345328',
            '1151 3712 496 284 347436',
            'pair 2,3 35 -> 0',
            'pair 2,7 36 -> 3',
            '-32 48 -24 -12 0 128 64 0 8 0 0 0 0 8 1',
            '-32 48 -24 -4 0 128 64 0 8 0 0 0 0 8 1',
            '-32 48 -24 4 0 64 64 0 8 0 0 0 0 8 1',
        ]
    print("Conductor 120, valuation 15/2. Outside the vacuum block at three, at most three projections for (2,7).")


if __name__ == "__main__":
    run()
