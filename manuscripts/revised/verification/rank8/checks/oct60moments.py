"""Signed orbit moments for eight orders at conductor 60."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60gain import inputs

source = Path(__file__).resolve()

def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    text = inputs() + source.with_suffix('.txt').read_text(encoding='ascii')
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'oct60moments'
        execute([os.environ.get('CXX','c++'), '-O3', '-std=c++17',
                 str(source.with_suffix('.cc')), '-o', str(binary)], check=True)
        answer = execute([str(binary)], input=text, text=True, stdout=PIPE, check=True)
    rows = [tuple(map(int, line.split())) for line in answer.stdout.splitlines()]
    assert rows == [
        (12, 65536, 16384, 19, 6876), (16, 65536, 16384, 19, 9473),
        (21, 65536, 16384, 19, 7057), (27, 65536, 16384, 19, 6984),
        (38, 262144, 65536, 19, 4463), (48, 262144, 65536, 19, 4478),
        (60, 131072, 32768, 19, 4132), (61, 131072, 32768, 19, 11200),
        (78, 8)]
    print('Conductor 60, h=20, class 1791. All eight remaining orders excluded.')

if __name__ == '__main__':
    run()
