"""Exclude precision eight in the multiquadratic field of conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultinext'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe), str(src.with_suffix('.txt'))], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'q 8 unit subgroup 512',
            'j 0 orders 1630 pairs 7306722 preliminary 47374 types 4990',
            'mass 1868788 spectral 96978 signed 401080 R4 5873 R8 3280 R16 3254',
            'shapes 12 32 284 0',
            'j 2 orders 696 pairs 427496 preliminary 3136 types 454',
            'mass 10479 spectral 730 signed 3162 R4 1024 R8 922 R16 914',
            'shapes 0 0 0 52']
        print(result.stdout,end='')


if __name__=='__main__':
    run()
