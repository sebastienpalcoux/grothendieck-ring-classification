"""The vacuum row for the unequal norms in the pair (2,7)."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairtransport as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix('.cc')
COUNTS = [
    'unit classes 32768 with odd projections 32768 reduction at eight 512',
    'q 16 unit subgroup 32768',
    'Pair 2,7 522 unequal 48',
]


@lru_cache(maxsize=1)
def _check():
    if not __debug__:
        raise SystemExit('Assertions are required')
    sources = (octmultisplit.projection(), prior.records())
    with TemporaryDirectory() as folder:
        exe = Path(folder)/'defects'
        execute([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                 str(SOURCE), '-o', str(exe)], check=True)
        p = execute([str(exe), *map(str, sources)], cwd=SOURCE.parent,
                    stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


def records(j=0):
    _check()
    return prior.records(j)


def supports(j=0):
    _check()
    return prior.supports(j)


def cases(j=0):
    _check()
    return prior.cases(j)


def run():
    _check()
    print('The 48 lifts with unequal norms in the pair (2,7) pass the vacuum row restriction.')


if __name__ == '__main__':
    run()
