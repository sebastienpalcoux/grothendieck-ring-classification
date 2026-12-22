"""Error bounds for the balanced pair (2,3), at v2(D)=7."""
from fractions import Fraction as Q
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairtrace as prior
from itertools import product, combinations_with_replacement
PROFILES=[(8,0,-14,24),(8,8,-10,32),(8,8,-10,28)]
import octmultisplit
from octmultifivepairbound import COND, MODE, bound, lists, sign, upper_energy
from octmultieightangle import divided

SOURCE = Path(__file__).resolve().with_suffix(".cc")


def lower(rows, x, y, t, k, l, rates):
    f = x+y+t+sum(2*v-v*v for v in rates)
    for i, w, rays in rows:
        d = MODE[i]
        a = x-sum(v*v*sign(d, g) for g, v in enumerate(rates, 1))
        b = y+2*sum(v*sign(d, g) for g, v in enumerate(rates, 1))
        c = k if d == 2 else l if d == 3 else 0
        f += w*min(divided(a*p+b*q+t*z, COND[i])-c*q for p, q, z in rays)
    return f/8


def bounds():
    src = iter(SOURCE.with_suffix(".txt").read_text().splitlines())
    eps = Q(1, 10**7)

    def row(scale):
        return [Q(int(v), scale) for v in next(src).split()]

    for i, p in enumerate(PROFILES[:3], 1):
        a, b, r, v = p
        u = tuple(j for x in (a, b, 16, 0, 16, 0) for j in (32-x, x))
        rows = list(lists(tuple(Q(x, 32) for x in ((32+v)//2, *u, 0, v, 0, r))))
        n, start, a, b = row(10**6)
        assert n*10**6 == i and Q(1, 10) < start < Q(1, 7)
        assert bound(rows, (), [()], a, b, 1) > start + eps
        for j, target in enumerate((12057 if i==1 else 11847,)):
            v, count = map(int, next(src).split())
            assert v == target and count > 0
            lo = start
            for _ in range(count):
                hi, x, y, t, k, l, *r = row(10**6)
                if not hi:
                    hi = Q(1, 7)
                assert lo < hi <= Q(1, 7) and len(r) == 7
                m = (k, l)[j]
                assert m >= 0 and 57*k == 100*l
                lhs = lower(rows, x, y, t, k, l, r) - m*Q(v, 80000)
                assert lhs > max(upper_energy(z)+t*z for z in (lo, hi)) + eps
                lo = hi
            assert lo == Q(1, 7)
    assert next(src, None) is None


C, DEC = Q(57,100), Q(104,1000)


def mono(a, b, c, lo, hi):
    """Minimum of a + b x + c x² on the interval."""
    value = min(a+lo*(b+lo*c), a+hi*(b+hi*c))
    if c > 0 and 2*c*lo <= -b <= 2*c*hi:
        value = min(value, a-b*b/(4*c))
    return value


def loss(A, B, N):
    """Lower bounds on A d + B ||s-v||² + C e + N (||t||²-1)."""
    R = A+2*B

    def mixed(r, t):
        return mono(A+B+C-N, -R-C*r, B+N*r*r, -t, t)/8

    def extra(r, t):
        return mono(C-N, -C, N+B/(r*r), -t, t)/2

    s = Q(1,3)
    a = mono(A+B, -R, B, -s, s)/4
    b = mono(C-N, -C, N, -1, s)/4
    # On the two triangles |y/x| between 5/3 and 9/5 and |y| <= 3,
    # check all sides and any interior positive definite minimum.
    slopes = (Q(5,3), Q(9,5), -Q(5,3), -Q(9,5))
    h = min(mixed(r, 3/abs(r)) for r in slopes)
    for r in (-1, 1):
        h = min(h, mono(A+B-2*C+8*N, -r*R, B, Q(5,3), Q(9,5))/8)
    if B > 0 and N > 0:
        x, y = R/(2*B), C/(2*N)
        if y <= 3 and Q(5,3)*abs(x) <= y <= Q(9,5)*abs(x):
            h = min(h, (A+B+C-N-R*x/2-C*y/2)/8)
    t = min(extra(Q(3,2), Q(3,2)), extra(Q(7,4), Q(3,2)), extra(Q(2), Q(2,3)))
    return (a, b, min(mixed(r, s) for r in (-1,1)),
            min(mixed(r, s) for r in (-3,3)), h, t)


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def patterns():
    # Per phase multipliers for d-3A/4 and -T.
    part = [(i, j, k, l, h, t) for i,j,k,l,h,t in
            product(range(5),range(5),range(9),range(9),range(9),range(3))
            if 2*max(i,j+2*t)+k+l+h <= 8]
    for a,n in ((1000,3500), (17500,0), (0,4400), (5000,0)):
        f = loss(1-Q(a,10000), Q(3*a,40000), Q(n,10000))
        part = [p for p in part if dot(p,f) < DEC]
    assert len(part) == 9 and not any(p[0] for p in part)

    dual = ((0,-20430,14121,0,10430), (38538,-17581,21978,0,0),
            (0,5000,0,3000,3000), (80000,-100000,-100000,0,5611),
            (0,-28756,17116,0,0), (44225,-18365,18400,0,0))
    pairs = list(combinations_with_replacement(part, 2))
    for row in dual:
        m, a, b, n, k = (Q(t,10000) for t in row)
        assert min(m,n,k) >= 0
        f, g = loss(a,b,n), loss(1-m-a,3*m/4-b,k)
        pairs = [(x,y) for x,y in pairs
                 if max(dot(x,f)+dot(y,g), dot(y,f)+dot(x,g)) < DEC]
    names = dict(zip(("00000","00010","00020","00100","10000",
                      "10010","10020","20020"), "ABCDEFGH"))

    def code(x):
        return names["".join(map(str,x[1:]))]

    expected = set("AA AE AF AH BB BG CC DD FF".split())
    assert {"".join(sorted((code(x),code(y)))) for x,y in pairs} == expected


COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Profile 8 0 -14 24 108",
    "Profile 8 8 -14 32 108",
    "Profile 8 8 -10 28 120",
    "Profile 8 8 -10 32 108",
    "Lattices 2",
]


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    bounds()
    patterns()
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    with TemporaryDirectory() as d:
        exe = Path(d)/"budget"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O2",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), *map(str, sources)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    print("Conductor 120. Nine pairs of possibilities at eight and twenty-four.")


if __name__ == "__main__":
    run()
