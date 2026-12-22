"""Real signs on the two supports at conductor 120, valuation 15/2."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultisignpair'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], cwd=src.parent, stdout=PIPE, check=True, text=True)
        assert [t.rstrip() for t in result.stdout.splitlines()] == [
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 2 after odd tests 35840 spans 462 1872 2840',
            'orders 1781',
            '1120 j3 3300 3311 4400 5500',
            '1120 j7 1100 1401 2200 2700 4110 4411 7200 7700',
            '1145 j3 3300 5500',
            '1145 j7 1100 1401 2200 2700 4110 4411 7200 7700',
            '1147 j3 3300 5500',
            '1147 j7 1100 1401 2200 2700 4110 4411 7200 7700',
            '1149 j3 3300 5500',
            '1149 j7 1100 1401 2200 2700 4110 4411 7200 7700',
            '1151 j3 3300 5500',
            '1151 j7 1100 1401 2200 2700 4110 4411 7200 7700',
        ]
    print("Conductor 120, valuation 15/2. The pair (2,3) requires index 1120 and two sign characters 3.")


if __name__ == "__main__":
    run()
