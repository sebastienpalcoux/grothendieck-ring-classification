"""Exact integer pentagon and unitarity tests for C7+42."""
from fractions import Fraction as Rat
from math import isqrt
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

Q = 1 << 50


def sqrt_approx(x):
    """Nearest dyadic from below with denominator Q."""
    return isqrt(int(x * Q**2))


def root(k):
    """Real and imaginary part of zeta_7**k, each to within 1/Q."""
    if k == 0:
        return Q, 0
    if k > 3:
        x, y = root(7-k)
        return x, -y

    # x^3+x^2-2x-1 has one root each in (-2,-1),(-1,0),(1,2),
    # namely 2*cos(2*pi*k/7) for k=3,2,1 in that order.
    a = Rat([0, 1, -1, -2][k])
    b = a + 1
    for _ in range(100):
        x = (a + b) / 2
        if (x**3 + x**2 - 2*x - 1 > 0) == (k != 2):
            b = x
        else:
            a = x
    re = round((a+b)*Q/4)
    if not (re-1 < a*Q/2 < b*Q/2 < re+1):
        raise ArithmeticError("real part of seventh root")
    im = sqrt_approx(1-(a/2)**2)
    if im != sqrt_approx(1-(b/2)**2):
        raise ArithmeticError("imaginary part of seventh root")
    return re, im


def constants():
    for j in range(7):
        yield from root(j)
    s = sqrt_approx(Rat(3, 4))
    yield from (s, Q//2, -s, Q//2, 0, -Q)
    h = 1 << 100
    z = isqrt(7*h*h)
    bounds = [21 + 8*Rat(v,h) for v in (z, z+1)]

    def factors(d):
        return int(Q/d), sqrt_approx(1/d), sqrt_approx(Rat(1,7)), sqrt_approx(1/(7*d))

    if factors(bounds[0]) != factors(bounds[1]):
        raise ArithmeticError("dimension factors")
    yield from factors(bounds[0])


def run():
    source = Path(__file__).resolve().with_suffix('.cc')
    text = ' '.join(map(str, constants())) + '\n' + source.with_suffix('.txt').read_text()
    with TemporaryDirectory() as folder:
        binary = Path(folder) / 'a4'
        execute([os.environ.get('CXX','c++'), '-std=c++17', '-O3',
                 str(source), '-o', str(binary)], check=True)
        reply = execute([str(binary)], input=text, stdout=PIPE, check=True, text=True)
    if reply.stdout.strip() != "A4 3584 42410578 302 2286144 186":
        raise ArithmeticError(reply.stdout)
    print("C7+42 passed 3584 unitarity rows, 42410578 direct pentagon")
    print("entries and 2286144 reduced cubic tests.")


if __name__ == '__main__':
    run()
