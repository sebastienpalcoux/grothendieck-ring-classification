"""Bound the trace denominator in the multiquadratic field of conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultiunits'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'q 8 unit subgroup 512',
            'j 0 projective 1664 spans 174',
            'j 2 projective 2560 spans 198',
            'q 16 unit subgroup 32768',
            'j 0 projective 34816 spans 410 1442 1692 8 0',
            'j 2 projective 65536 spans 878 3696 7088 1440 0']
        print(result.stdout,end='')


if __name__=='__main__':
    run()
