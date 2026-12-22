"""Conductor sixty, case 1791 at h=16. Span test on the projected spectra."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os
import oct60wide


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'oct60span'
        execute([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                 str(src), '-o', str(binary)], check=True)
        reply = execute([str(binary)], input=oct60wide.inputs(),
                        text=True, stdout=PIPE, check=True)
    rows = [tuple(map(int, line.split())) for line in reply.stdout.splitlines()]
    assert rows == [(200,384000,384000), (14106,48,10754,47)]
    print('Conductor sixty, class 1791 at h=16. The span test leaves 10754 tuples in 47 orders.')


if __name__ == '__main__':
    run()
