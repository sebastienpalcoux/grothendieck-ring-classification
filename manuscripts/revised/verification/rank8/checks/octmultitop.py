"""Verify the lattice and mass bounds in the highest dyadic level test."""
import os
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from itertools import product
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
S = 10**12
DEN = 8*384*S
D = (1, 12, 8, 24, 5, 60, 40, 120)
regular = (
    (0, 0, 0, 0, 0, 0, 0, 16),
    (0, 0, 0, 0, 0, 0, 8, 8),
    (0, 0, 0, 0, 0, 0, 16, 0),
    (0, 0, 0, 0, 0, 8, 0, 8),
    (0, 0, 0, 0, 0, 8, 8, 0),
    (0, 0, 0, 0, 0, 16, 0, 0),
    (0, 0, 0, 2, 0, 4, 8, 4),
    (0, 0, 0, 8, 0, 0, 0, 8),
    (0, 0, 0, 8, 0, 2, 0, 4),
    (0, 0, 0, 8, 0, 8, 0, 0),
    (0, 0, 2, 2, 2, 2, 0, 0),
    (0, 0, 4, 2, 0, 4, 0, 0),
    (0, 2, 0, 2, 0, 2, 0, 4),
    (0, 2, 0, 4, 0, 0, 0, 8),
    (0, 4, 0, 0, 0, 0, 0, 4),
    (0, 4, 0, 2, 0, 8, 0, 0),
)
special = (0, 0, 0, 4, 0, 4, 0, 0)
weights = dict(L=[], M=[], P=[])
for row in Path(__file__).with_name("octmultitop.txt").read_text().splitlines():
    k, *v = row.split()
    w = tuple(Q(int(a), 10**6) for a in v)
    assert len(w) == (10 if k == "P" else 3) and max(map(abs, w)) <= 100
    weights[k].append(w)

def floor(x):
    return x.numerator // x.denominator

def sign(g, i):
    return (-1)**bin(g & i).count("1")

def ratio(x, d):
    # Lower approximation to S*x/sqrt(d).
    return floor(x*(isqrt(S*S*d) + int(x < 0))/d)

@lru_cache(None)
def coefficients(w, i=0, j=0):
    x, y, t, *r = w
    p, z = [x]+[Q(0)]*7, [y]+[Q(0)]*7
    if r:
        p[1:] = [-a*a for a in r]
        z[1:] = [2*a for a in r]
    if i:
        if j:
            z[i] += j
        else:
            p[i] += 1
    c = floor(S*(sum(p)+sum(z)+t))
    def mode(h):
        a, b = [sum(sign(g,h)*q[g] for g in range(8)) for q in (p,z)]
        d = D[h]
        if d % 3 == 0:
            return (ratio(-max(abs(a), 2*abs(b), Q(3,2)*abs(t)), d),)
        slots = ((1,-1), (-Q(1,2),-1), (0,1)) if d == 5 else (
            (1,0), (-1,0), (0,2), (0,-2))
        u = (1,-Q(1,5)) if d == 8 else (1,-1)
        eps = 1 if d == 40 else -1
        pairs = ((1,1), (-Q(1,3),1), (0,-Q(1,2)))
        return tuple(ratio(min(v*(l*(X*a+Y*b)+eps*m*X*t)
                               for l,m in pairs for v in u), d) for X,Y in slots)
    return c, [None]+[mode(h) for h in range(1,8)]

def lower(n, w, i=0, j=0, fixed=None):
    c, h = coefficients(w,i,j)
    v = 384*c
    for k in range(1,8):
        if fixed is None or k not in (2,4):
            v += 24*(16-n[k])*min(h[k])
    if fixed is not None:
        Y, u, X, r = fixed
        f, g, b, e = h[2]
        v += 3*min((a+X)*f+(a-X)*g+(64-a+Y)*b+(64-a-Y)*e
                   for a in (abs(X),64-abs(Y)))
        f, g, b = h[4]
        v += 2*min((t+2*r)*f+2*(t-r)*g+3*(t-u)*b
                   for t in (max(r,-2*r,u),(64+u)//2))
    return v

def mixed(n):
    l = Q(113,1000)
    assert max(Q(lower(n,w),DEN) - w[2]*l for w in weights["L"] if w[2]>0) > Q(1,10**8)
    if any(Q(lower(n,w),DEN) - w[2]/7 > Q(1,10**8) for w in weights["L"] if w[2]>=0):
        return None
    E = 0
    for i in range(1,8):
        def b(j):
            return max(Q(lower(n,w,i,j),DEN)-w[2]/7 for w in weights["M"] if w[2]>=0) - Q(1,10**8)
        p = b(0)
        assert p>0
        E += min(b(1),b(-1))**2/p
    assert E < Q(7,2)
    return E

def B(x):
    y = x*(1-6*x)
    return 7-30*x-12*Q(isqrt(floor(S*S*y)),S)

cuts = [Q(i,1000) for i in (113,118,123,128,133,138)]+[Q(1,7)]
lines = []
for k in ("L","P"):
    for w in weights[k]:
        v = [w[2]*x+(B(x) if k=="P" else 0) for x in cuts]
        threshold = [floor(DEN*(max(a,b)+Q(1,10**7))) for a,b in zip(v,v[1:])]
        lines.append((w,threshold))
def pure(n, fixed=None):
    todo = list(range(len(cuts)-1))
    for w,threshold in lines:
        x = lower(n,w,fixed=fixed)
        todo = [i for i in todo if x<=threshold[i]]
        if not todo:
            return True
    return False

def tuples():
    for r in range(-28,64,8):
        for u in range(-64,65,8):
            if u < max(2*r,-4*r)-64:
                continue
            for X,Y in product(range(-56,64,16),range(-64,65,8)):
                if (Y+u)%16==0 and abs(X)+abs(Y)<=64:
                    yield (Y,u,X,r)

def angles():
    assert len(set(regular))==16 and all(len(n)==8 for n in regular)
    for n in regular+(special,):
        mixed(n)
    for n in regular:
        assert pure(n)
    F = list(tuples())
    assert len(F)==3872
    left = [s for s in F if not pure(special,s)]
    assert left == [(-32,64,8,-28)]

def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultitop'
        execute([os.environ.get('CXX','c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines() == [
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 2 after odd tests 35840 spans 462 1872 2840',
            'orders 1781',
            '225 346 31 0',
            '241 346 31 0',
            '1120 251 12 0',
            'special 1145 tuples 3872 lifts 12250',
            '1145 147 13 4',
            'special 1147 tuples 3872 lifts 9000',
            '1147 147 13 4',
            'special 1149 tuples 3872 lifts 10120',
            '1149 272 17 4',
            'special 1151 tuples 3872 lifts 11000',
            '1151 272 17 4',
            '1195 251 12 0',
            '1197 251 12 0',
            'Total spectra 51',
        ]
    angles()
    print("Conductor 120, valuation 15/2. The last rotation excludes dyadic levels above sixteen.")

if __name__ == '__main__':
    run()
