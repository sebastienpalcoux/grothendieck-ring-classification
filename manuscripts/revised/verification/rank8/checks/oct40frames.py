"""Check the orbit restrictions on the two columns at forty."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'oct40frames'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'orders j,e=2,4 232 502',
            'order 105 line 8 c 0 -8 rows 125 leaves 4535 counts 16 8 0',
            'order 105 line 8 c 0 8 rows 125 leaves 4535 counts 16 8 0',
            'order 105 line 12 c -16 -8 rows 52 leaves 145 counts 4 4 4',
            'order 105 line 12 c -16 8 rows 52 leaves 145 counts 4 4 4',
            'order 105 line 12 c 0 -8 rows 84 leaves 289 counts 12 4 4',
            'order 105 line 12 c 0 8 rows 84 leaves 289 counts 12 4 4',
            'order 105 line 12 c 16 -8 rows 52 leaves 145 counts 4 4 4',
            'order 105 line 12 c 16 8 rows 52 leaves 145 counts 4 4 4',
            'order 229 line 8 c 0 -16 rows 77 leaves 1514 counts 8 0 0',
            'order 229 line 8 c 0 0 rows 193 leaves 8618 counts 44 8 0',
            'order 229 line 8 c 0 16 rows 77 leaves 1514 counts 8 0 0',
            'order 229 line 12 c -16 0 rows 68 leaves 195 counts 8 4 4',
            'order 229 line 12 c 0 0 rows 112 leaves 375 counts 20 4 4',
            'order 229 line 12 c 16 0 rows 68 leaves 195 counts 8 4 4']
        print(result.stdout,end='')


if __name__=='__main__':
    run()
