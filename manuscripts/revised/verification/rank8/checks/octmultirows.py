"""The two auxiliary columns at conductor 120, valuation 15/2."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultirows'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], cwd=src.parent, stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines() == [
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 2 after odd tests 35840 spans 462 1872 2840',
            'orders 1781',
            '1120 complementary rows passed',
            '1145 complementary rows passed',
            '1147 complementary rows passed',
            '1149 complementary rows passed',
            '1151 complementary rows passed',
        ]
    print("Conductor 120, valuation 15/2. The conductor-twelve columns pass the span test on all five orders.")


if __name__ == "__main__":
    run()
