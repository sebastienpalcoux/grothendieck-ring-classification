"""Check local cubic moments on the remaining dyadic orders at conductor forty."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'oct40local'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'orders j,e=2,4 232 502',
            'order 60 rows 2206 tests 8 survivors 0',
            'order 105 allows a nonconstant sign',
            'order 144 rows 2206 tests 8 survivors 0',
            'order 228 rows 4598 tests 8 survivors 0',
            'order 229 allows a nonconstant sign',
            'order 243 rows 2206 tests 8 survivors 0',
            'order 255 rows 2206 tests 8 survivors 0']
        print(result.stdout,end='')


if __name__=='__main__':
    run()
