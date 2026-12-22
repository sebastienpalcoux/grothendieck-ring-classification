"""Test the valuations and the Verlinde moments at conductor forty."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octforty'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'j=0 classes at 16,32,64: 180 0 0',
            'j=1 classes at 16,32,64: 0 0 0',
            'j=2 classes at 16,32,64: 232 480 0',
            'j=3 classes at 16,32,64: 0 0 0',
            'orders j,e=2,5 480 208',
            'minimal translate spans 112, total nodes 1789816, survivors 0']
        print(result.stdout,end='')


if __name__=='__main__':
    run()
