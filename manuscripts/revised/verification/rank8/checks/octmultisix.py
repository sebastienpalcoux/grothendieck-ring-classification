"""Test the Verlinde moments and induction parity in the multiquadratic field of conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultisix'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 0 after odd tests 17280 spans 184 556 268',
            'orders 1320',
            'spans 472 exclusions 211 259 2']
        print(result.stdout,end='')


if __name__=='__main__':
    run()
