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
        (8192, 118720, 50880, 0, 5280, 3200, 320),
        (43, 50, 50, 404, 366, 12, 12, 9, 3, 2, 0),
        (43, 88, 88, 1398, 1397, 0, 0, 1, 0, 0, 0),
        (8192, 74240, 0, 0, 0, 0, 480),
        (43, 51, 51, 56, 0, 28, 28, 0, 0, 0, 0),
        (43, 90, 90, 84, 0, 42, 42, 0, 0, 0, 0),
    ]
    print('Conductor 60, H(0,0) and H(1,1), no surviving pairs.')


if __name__ == '__main__':
    run()
