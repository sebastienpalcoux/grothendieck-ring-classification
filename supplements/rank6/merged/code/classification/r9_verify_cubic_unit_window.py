"""Certify the large cubic window. Use --exponent 100 for a short replay.

The default exponent is 1000. The large scan requires a C++17 compiler and GMP.
All bounds, fields, units, integrality tests and profile tests are exact.
"""
import argparse
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor

from sympy import Matrix, Poly, divisors, symbols

ONE = (1, 0, 0)
T = (0, 1, 0)
SQUARE = (0, 0, 1)
BASIS = (ONE, T, SQUARE)


class Field:
    def __init__(self, conductor, polynomial, sigma_t):
        self.conductor = conductor
        self.polynomial = polynomial
        self.sigma_t = sigma_t
        self.sigma_square = self.mul(sigma_t, sigma_t)
        _, m, ell = polynomial
        self.traces = (3, -ell, ell*ell-2*m)

    def mul(self, x, y):
        n, m, ell = self.polynomial
        a, b, c = x
        d, e, f = y
        z4 = c*f
        z3 = b*f+c*e-ell*z4
        return (a*d-n*z3, a*e+b*d-n*z4-m*z3, a*f+b*e+c*d-m*z4-ell*z3)

    def sigma(self, x):
        a, b, c = x
        return tuple(z+b*v+c*w for z, v, w in zip((a, 0, 0), self.sigma_t, self.sigma_square))

    def adj(self, x):
        y = self.sigma(x)
        return self.mul(y, self.sigma(y))

    def norm(self, x):
        result = self.mul(x, self.adj(x))
        assert result[1:] == (0, 0)
        return result[0]

    def trace(self, x):
        return sum(i*j for i, j in zip(x, self.traces))

    def gram(self, x):
        return Matrix([[self.trace(self.mul(x, self.mul(a, b))) for a in BASIS] for b in BASIS])

    def unit_powers(self, u, bound):
        v = self.adj(u)
        assert self.mul(u, v) == ONE
        p, q = [ONE], [ONE]
        for _ in range(bound):
            p.append(self.mul(p[-1], u))
            q.append(self.mul(q[-1], v))
        return q[:0:-1]+p


FIELDS = (Field(7, (-1, -2, 1), (-2, 0, 1)), Field(9, (1, -3, 0), (-2, 0, 1)))


def certify_units(k):
    x = symbols("x")
    n, m, ell = k.polynomial
    p = Poly(x**3+ell*x**2+m*x+n, x)
    assert p.discriminant() == k.conductor**2
    assert k.sigma(k.sigma(k.sigma(T))) == T and k.sigma(T) != T
    assert k.norm(SQUARE) == 1
    cuts = (-4, Fraction(-1, 2), Fraction(-1, 4), Fraction(1, 4),
            Fraction(1, 2), 4)
    intervals = [(a,b) for a,b in zip(cuts,cuts[1:]) if p.eval(a)*p.eval(b)<0]
    assert len(intervals) == 3 and (cuts[2], cuts[3]) not in intervals
    assert (cuts[1], cuts[2]) in intervals or (cuts[3], cuts[4]) in intervals

    inverse = k.gram(ONE).inv()
    bounds = [isqrt(int(768*inverse[j,j])) for j in range(3)]
    powers = k.unit_powers(SQUARE, 3)
    generated = {k.mul(u, k.sigma(v)) for u, v in product(powers, repeat=2)}
    count = 0
    for z in product(*(range(-b, b+1) for b in bounds)):
        if k.trace(k.mul(z,z)) > 768 or k.trace(z) <= 0:
            continue
        q = k.adj(z)
        if k.trace(q) <= 0 or k.mul(z, q) != ONE:
            continue
        count += 1
        assert z in generated
    assert count == {7:22, 9:13}[k.conductor]


def rows_for_scale(t, c):
    # sum(1/f_i)=(t-c)/t, and each f_i divides t, the content of D.
    denominators = [f for f in divisors(t) if f >= 4]
    rows = []
    for i, a in enumerate(denominators):
        if not t < (t-c)*a <= 3*t:
            continue
        for b in denominators[i:]:
            den = (t-c)*a*b-t*(a+b)
            if den <= 0:
                continue
            h, rem = divmod(t*a*b, den)
            if not rem and h >= b and t%h==0:
                rows.append((a,b,h))
    return rows


def within(poly, height):
    # The elementary symmetric functions of height minus the three real
    # roots are nonnegative exactly when every root is at most height.
    a,b,c = poly
    return min(3*height-a,3*height*height-2*a*height+b,
               height**3-a*height**2+b*height-c) >= 0


def parse(k, exponential_height, lines):
    H = 10**exponential_height
    profiles = set()
    counts = None
    for line in lines.splitlines():
        words = line.split()
        if words[0] == "count":
            _, c, units, passes = words
            assert int(c) == k.conductor
            counts = int(units), int(passes)
            continue
        assert words[0] == "packet" and int(words[1]) == k.conductor
        _, _, i, j, c, scale_gcd, *d = words
        c, scale_gcd = int(c), int(scale_gcd)
        d = tuple(map(int,d))
        assert gcd(*d)==1 and k.trace(k.adj(d)) == c*k.norm(d)
        for t in divisors(scale_gcd):
            if not c < t <= 4*c:
                continue
            D = tuple(t*v for v in d)
            a,b,n = k.trace(D), k.trace(k.adj(D)), k.norm(D)
            if within((a,b,n), 10**6) or not within((a,b,n), H):
                continue
            if k.conductor*(b*b-3*a*n)>n*n:
                continue
            for rows in rows_for_scale(t,c):
                profiles.add((a,b,n,*rows))
                if n%k.conductor**2:
                    gram = k.gram(ONE).inv()*k.gram(D)*k.gram(ONE).inv()
                    assert any(not v.is_Integer for v in gram)
                else:
                    assert len(set(rows))==3
                    assert isqrt(n*prod(rows))**2 != n*prod(rows)
    assert counts is not None
    if exponential_height == 1000:
        assert counts == {7:(2524952, 33), 9:(1562180, 20)}[k.conductor]
    print(f"Conductor {k.conductor}: {counts[0]} unit orbits, {counts[1]} "
          f"scale gcds, {len(profiles)} elementary spectra.", flush=True)
    return profiles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exponent", type=int, default=1000)
    options = parser.parse_args()
    assert options.exponent >= 7
    for k in FIELDS:
        certify_units(k)
    here = Path(__file__).resolve().parent
    with TemporaryDirectory() as work:
        binary = Path(work)/"cubic-unit-scan"
        subprocess.run(["c++", "-std=c++17", "-O3", here/"r9_cubic_unit_scan.cpp",
                        "-lgmpxx", "-lgmp", "-o", binary], check=True)
        def scan(k):
            return subprocess.check_output([binary, str(options.exponent), str(k.conductor)],text=True)
        with ThreadPoolExecutor(max_workers=2) as executor:
            outputs = list(executor.map(scan, FIELDS))
        profiles = [parse(k,options.exponent,log) for k,log in zip(FIELDS,outputs)]
    assert profiles == [{(2493764,25836720,48228544,4,7,14),
                         (2850016,33745920,71991296,4,4,32)},set()]
    print(f"All additional cubic spectra excluded through 10^{options.exponent}.")


if __name__ == "__main__":
    main()
