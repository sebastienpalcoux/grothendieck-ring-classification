"""Run the rank-8 algebra replay and check the proposed projection."""
import os
from fractions import Fraction
from itertools import product
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def verify(answer):
    lines = answer.splitlines()
    if len(lines) != 126 or lines[-1] != 'A3 134608 716 716':
        raise ArithmeticError(answer[-180:])
    S = range(5)
    z = dict(zip(product(S, repeat=3), (int(q) for q in lines[:-1])))
    h = [1000000, 6498991, 7196766, 6498991, 7196766]
    p = [(18997284, 0), (1855481, -2654021), (-1696516, -1850833),
         (1855481, 2654021), (-1696516, 1850833)]
    v = [(43585874, 0), (27666662, -39573509), (-28012348, -30560390),
         (27666662, 39573509), (-28012348, 30560390)]
    t = sum(a*a+b*b for a, b in v)
    if not 189*t < 1000*v[0][0]**2 < 191*t:
        raise ArithmeticError('Projection entry')
    if max(a*a+b*b for a,b in p[1:]) >= 3300000**2:
        raise ArithmeticError('Coefficient size')
    diff = Fraction(0)
    for b, c in product(S, repeat=2):
        u, w = v[c]
        x, y = v[b]
        for j, val in enumerate((u*x+w*y, w*x-u*y)):
            r = sum(p[a][j]*z[a,b,c] for a in S)
            err = Fraction(r*h[c], 10**8*2**100*h[b]) - Fraction(val, t)
            diff = max(diff, abs(err))
    if diff > Fraction(1, 10**6):
        raise ArithmeticError('Convolution estimate')
    print('A3 passed the A2 replay, 134608 associativity coordinates,')
    print('two sets of 716 cup coordinates and the convolution estimate.')


def run():
    source = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        binary = Path(folder) / 'a3'
        execute([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                 str(source), '-o', str(binary)], check=True)
        answer = execute([str(binary), str(source.with_name('a2.txt')),
                          str(source.with_suffix('.txt'))], stdout=PIPE,
                         check=True, text=True)
        verify(answer.stdout)


if __name__ == '__main__':
    run()
