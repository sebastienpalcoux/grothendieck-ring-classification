"""Replay the integer certificate for the rank-eight ring R_15.

Only generation of the proposed matrices uses floating point.
On systems with low precision long double use a C++17 compiler
providing both __float128 and __int128.
"""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    source = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        binary = Path(folder) / 'a2'
        execute([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                 str(source), '-o', str(binary)], check=True)
        with source.with_suffix('.txt').open('rb') as table:
            answer = execute([str(binary)], stdin=table, stdout=PIPE,
                             check=True, text=True)
    if answer.stdout.strip() != 'A2 295340 295000 8701280 10608 285280':
        raise ArithmeticError(answer.stdout)
    print("R_15 passed 295340 arrow and 295000 decomposition Gram tests,")
    print("8701280 intertwining, 10608 cup Gram and 285280 cup arrow tests.")


if __name__ == '__main__':
    run()
