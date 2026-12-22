"""Enumerate local dyadic orders in the multiquadratic field of conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultibase'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        rows = [list(map(int,line.split())) for line in result.stdout.splitlines()[1:]]
        assert [r[:2] for r in rows] == [[e,j] for e in (1,2) for j in range(4)]
        assert [sum(col) for col in zip(*[r[2:] for r in rows])] == [24281,83,72,185884,0]
        print(result.stdout, end='')


if __name__ == '__main__':
    run()
