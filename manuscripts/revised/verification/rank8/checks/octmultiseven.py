"""Test the center dimension sum in the multiquadratic field of conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultiseven'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'q 16 unit subgroup 32768',
            'span 1 projective 16 matches 16 pairs 21',
            'span 2 projective 16 matches 16 pairs 21',
            'span 3 projective 16 matches 16 pairs 21',
            'span 4 projective 16 matches 16 pairs 21',
            'span 5 projective 16 matches 16 pairs 21',
            'span 6 projective 16 matches 16 pairs 21',
            'span 7 projective 16 matches 16 pairs 21',
            'span 8 projective 16 matches 16 pairs 21']
        print(result.stdout,end='')


if __name__=='__main__':
    run()
