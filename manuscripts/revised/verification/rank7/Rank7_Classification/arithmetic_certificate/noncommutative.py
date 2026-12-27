"""Exact arithmetic for the irrational noncommutative case.

Reconstruct the tensor from the two signs and the alternating trace.
The catalogue is read only for the final comparison.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt, lcm
from pathlib import Path
import json

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

I = range(7)
ONE, H, X, Y, Z, U, V = I
DUAL = (ONE, H, X, Y, Z, V, U)


def sf(n):
    return next(m for m in range(1, n+1) if n % m == 0 and isqrt(n//m)**2 == n//m)


def parameters():
    """Both bounds on the positive vacuum difference, including the norm squareclass."""
    for b, f in ((11, 3), (4, 23)):
        assert (1-F(2,b)-F(1,f))**2 > F(1,5)+F(4,max(b,f)**2)
    for s, c, loss in [(F(11,20),5,1), (F(11,20),8,2), (F(7,15),12,2)]:
        assert c*s*s > loss + 4*(1-s)/5
    out = {}
    for b, f in product(range(4,11),range(3,23)):
        s = 1-F(1,f)-F(2,b)
        for m in range(2,61):
            if sf(m) != m:
                continue
            c = m if m%4 == 1 else 4*m
            if c % sf(f) or c*s*s > 1+4*(1-s)/5:
                continue
            if s*s <= F(1,c)+F(4,lcm(b,f)**2*sf(c*f)):
                out.setdefault((b,f), []).append(c)
    assert list(out) == [(4,f) for f in (3,4,5,8,9,16,20)] + [
        (5,3),(5,4),(5,5),(6,3),(6,4)]
    assert out[4,5] == [5]
    return out


def choices(b,f,pair):
    """Test a single simple. The dual pair uses each entry twice."""
    A = b*f-b-2*f
    tmax = isqrt((2*b-4)//(1+pair))
    lmax = isqrt((f-1)//(1+pair))
    for t, l, L in product(range(-tmax,tmax+1),range(-lmax,lmax+1),range(b)):
        if 2*L < t*t+pair*b or (L-t-pair*b)%2:
            continue
        r2 = A*(b-L) - b*(b-2)*l*l - 2*b*l*t - f*t*t
        if r2 < 0 or isqrt(r2)**2 != r2:
            continue
        a = -F(b*l+f*t,A)
        if not r2 and (a <= 0 or a.denominator != 1):
            continue
        yield l,t,L,isqrt(r2)


def square_test(cases):
    found = {}
    for b,f in cases:
        if b > 4:
            dual = list(choices(b,f,1))
            if dual:
                assert (b,f) == (5,3) and all(l == 0 for l,t,L,r in dual)
                assert all(l == 0 for l,t,L,r in choices(b,f,0))
            continue
        signed = [(l,t,L,r) for l,t,L,r in choices(b,f,0) if abs(t)==1]
        if signed:
            found[f] = signed
    assert set(found) == {4,5,8,20} and found[4] == [(0,-1,3,0)]
    for p in (1,2,4):
        assert set(found[p*p+4]) == {(l,t,3,p) for t in (-1,1) for l in (0,-t)}
        assert [(a,b) for a,b in product(range(5),repeat=2)
                if a*a+b*b == 1+p*p and 4*(p*p+4)-8-8*a*a>=0] == [(1,p)]


def frame(p,alpha,epsilon):
    """All rows in catalogue order, with w primitive."""
    f = 4+p*p
    s = F(1,2)-F(1,f)
    w = [0,4//p,1,1,2,1,1]
    W = sum(u*u for u in w)
    t = [2,0,alpha,alpha,0,-alpha,-alpha]
    l = [1,-p*epsilon]+[(epsilon-alpha)//2]*2+[epsilon]+[(epsilon+alpha)//2]*2
    a = [((i==0)-F(l[i],f)-F(t[i],4))/s for i in I]
    rows = (l,t,w,a)
    for m,u in enumerate(rows):
        for n,v in enumerate(rows):
            assert sum(x*y for x,y in zip(u,v)) == ([f,8,W,1/s][m] if m==n else 0)
    G = [[4*((i==j)-F(l[i]*l[j],f)-s*a[i]*a[j]-F(w[i]*w[j],W))
          for j in I] for i in I]
    assert [G[i][i] for i in I] == [2,0,3,3,2,3,3]
    assert G[X][Z] == -1 and G[X][H] == 0
    return f,s,W,w,t,l,a,G


def square_products():
    short = []
    for p,alpha,epsilon in product((1,2,4),(-1,1),(-1,1)):
        f,s,W,w,t,l,a,G = frame(p,alpha,epsilon)
        def n(j,k):
            return (s*a[X]**2*a[j]+(2*a[X]*w[j]+a[j])/W+k*w[j]/(s*W)
                    + F(l[X]**2*l[j],f)+(alpha*G[X][j]+t[j])/4)
        for k in (0,1):  # Two values determine the affine function.
            if p == 4:
                assert n(X,k)-n(H,k) == F(3*alpha,4)
            elif p == 2:
                assert n(Z,k)-n(H,k) == -F(alpha,2)
            else:
                assert n(X,k) == F(5*k+27*alpha-epsilon,36)
        if p == 1:
            for k in range(1,28//13+1):
                if n(X,k).denominator == 1 and n(X,k) >= F(k,2):
                    short.append((k,alpha,epsilon))
    assert short == [(2,1,1)]
    return short[0]

def tensor():
    """Recover all 343 products from scalar traces, polarized matrix trace and h."""
    k,alpha,epsilon = square_products()
    f,s,W,w,t,l,a,G = frame(1,alpha,epsilon)
    h1,h2,h3 = (0,0,1,-1,0,0,0),(0,0,1,1,-2,1,1),(0,0,0,0,0,1,-1)
    def alternating(i,j,m):
        return F(sum(h1[u]*(h2[v]*h3[z]-h2[z]*h3[v])
                     for u,v,z in ((i,j,m),(j,m,i),(m,i,j))),2)
    assert sum(alternating(*indices)**2 for indices in product(I,repeat=3)) == 48
    def coefficient(i,j,m):
        triple = ((i,j,m),(j,m,i),(m,i,j))
        perron = (s*a[i]*a[j]*a[m]+sum(a[u]*w[v]*w[z] for u,v,z in triple)/W
                  + k*w[i]*w[j]*w[m]/(s*W))
        scalar = F(l[i]*l[j]*l[m],f)
        sym = sum(t[u]*G[v][DUAL[z]] for u,v,z in triple)-t[i]*t[j]*t[m]
        result = perron+scalar+sym/8+alternating(i,j,m)/2
        assert result.denominator == 1 and result >= 0
        return int(result)
    return [[[coefficient(i,j,DUAL[m]) for m in I] for j in I] for i in I]


def case_three():
    """Arithmetic of the last restriction test with three invertibles."""
    assert {f for f in range(4,13) if 9%(f-3)==0} == {4,6,12}
    for f,answer in [(4,(1,0)),(6,(0,1)),(12,(3,0))]:
        assert [(i,j) for i,j in product(range(4),repeat=2) if i*i+3*j*j==f-3] == [answer]
    # In the basis 1,x with x^2=4+12x at k=1.
    norm = lambda a,b: a*a+12*a*b-4*b*b
    res = [(1,0,1,0),(1,0,1,3),(1,1,6,9),(2,0,8,12),(0,1,2,3),(0,1,8,12)]
    assert [((a-u-2*v)//3,b//3) for u,v,a,b in res] == [
        (0,0),(0,1),(1,3),(2,4),(0,1),(2,4)]
    for j in [1,2]:
        assert F(norm(24,36),norm(3,3*j)) == F(640,9)


if __name__ == '__main__':
    case_three()
    cases = parameters()
    print('Allowed b,f and discriminants:', cases)
    square_test(cases)
    tab = tensor()
    print('Twelve sign choices at f=5,8,20. Unique height and signs:', square_products())
    root = Path(__file__).resolve().parents[1]
    catalogue = json.loads((root/'realized_rings.json').read_text())
    assert tab == catalogue['rings'][32]['N']
    print('Alternating trace reconstruction agrees with row 33 on all 343 entries.')
