"""Two conductor-60 orders by the dyadic supports of the mode at five."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60base import algebra, units

source = Path(__file__).resolve()


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    data = list(units) + [(i,) + v for i, v in algebra().items()]
    text = ''.join(' '.join(map(str, row)) + '\n' for row in data)
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'oct60pack'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(source.with_suffix('.cc')), '-o', str(binary)], check=True)
        reply = execute([str(binary)], input=text, stdout=PIPE, check=True, text=True)
    rows = [tuple(map(int, line.split())) for line in reply.stdout.splitlines()]
    assert rows == [
        (8192, 118720, 50880, 320),
        (43, 50, 1, 960, 1),
        (43, 88, 1, 2275, 0),
        (8192, 74240, 0, 480),
        (43, 51, 2, 2601, 0),
        (43, 90, 2, 8100, 0),
    ]
    print('Conductor 60, H(0,0) and H(1,1), no surviving pairs.')


if __name__ == '__main__':
    run()
