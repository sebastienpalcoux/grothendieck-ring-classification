"""Test the two highest trace denominators in the multiquadratic field of conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultianti'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'q 16 unit subgroup 32768',
            'j 0 spans at 128 8 spans at 16 4 residues at 16 64',
            'dyadic 32 with 3 32 with 3 and 5 32',
            'j 2 spans at 128 1440 spans at 16 24 residues at 16 768',
            'dyadic 384 with 3 128 with 3 and 5 0']
        print(result.stdout,end='')


if __name__=='__main__':
    run()
