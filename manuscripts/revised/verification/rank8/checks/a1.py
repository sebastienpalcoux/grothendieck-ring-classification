"""Exact pentagon, Gram and unitarity bounds for R_quat.

The data use decimal integer numerators over a common denominator 10**10.
The C++17 compiler needs a signed 128-bit integer type (__int128).
"""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    source = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        binary = Path(folder) / 'a1'
        execute([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                 str(source), '-o', str(binary)], check=True)
        with source.with_suffix('.txt').open('rb') as table:
            answer = execute([str(binary)], stdin=table, stdout=PIPE,
                             check=True, text=True)
    if answer.stdout.strip() != 'A1 38179 308992 1216 10713728 35 402':
        raise ArithmeticError(answer.stdout)
    print("Quaternion ring: 38179 complex entries, 308992 unitarity tests,")
    print("1216 Gram tests and 10713728 reduced pentagon tests. All passed.")


if __name__ == '__main__':
    run()
