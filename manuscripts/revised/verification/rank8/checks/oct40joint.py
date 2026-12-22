"""Verify the signs on the last dyadic orbits at conductor forty."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'oct40joint'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'orders j,e=2,4 232 502',
            'order 105 case 1 cells 256 kept 0',
            'order 105 case 2 cells 1024 kept 64',
            'order 105 case 3 cells 8192 kept 256',
            'order 229 case 1 cells 64 kept 0',
            'order 229 case 2 cells 256 kept 0',
            'order 229 case 3 cells 4096 kept 256']
        print(result.stdout,end='')


if __name__=='__main__':
    run()
