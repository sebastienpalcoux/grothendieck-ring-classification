"""Integral coordinates for small character rows in rank seven."""
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, isqrt, lcm


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def canonical(rows):
    """Normalize signs of nonunit columns, then sort them."""
    cols = list(zip(*rows))
    norm = [max(c,tuple(-t for t in c)) for c in cols[1:]]
    return tuple(zip(cols[0],*sorted(norm,reverse=True)))


@lru_cache(maxsize=8192)
def orthogonal(rows):
    """Nullspace with coordinate zero free. Return a common denominator."""
    a = [list(map(Q,r)) for r in rows]
    pivots = []
    for i in range(1,7):
        j = len(pivots)
        z = next((l for l in range(j,len(a)) if a[l][i]),None)
        if z is None:
            continue
        a[j],a[z] = a[z],a[j]
        a[j] = [t/a[j][i] for t in a[j]]
        for l in range(len(a)):
            if l != j and a[l][i]:
                a[l] = [x-a[l][i]*y for x,y in zip(a[l],a[j])]
        pivots.append(i)
    if len(a) != len(pivots):
        return None
    den = lcm(*(t.denominator for r in a for t in r))
    cols = []
    for i in range(7):
        if i in pivots:
            continue
        col = [0]*7
        col[i] = den
        for p,r in zip(pivots,a):
            col[p] = -int(den*r[i])
        cols.append(tuple(col))
    return den,cols


def sphere(rows,norm,unit):
    """Intersect the prescribed length sphere with the integral affine slice."""
    data = orthogonal(rows)
    if not data or norm < unit*unit:
        return
    den,cols = data
    def solve(i,u,budget):
        if i == len(cols)-1:
            v = cols[i]
            l,b = dot(v,v),dot(u,v)
            d = b*b+l*(norm*den*den-dot(u,u))
            if d<0 or isqrt(d)**2!=d:
                return
            for t in sorted({-b-isqrt(d),-b+isqrt(d)}):
                if t%l:
                    continue
                z = tuple(x+t//l*y for x,y in zip(u,v))
                if any(x%den for x in z):
                    continue
                row = tuple(x//den for x in z)
                assert row[0]==unit and dot(row,row)==norm
                assert all(dot(v,row)==0 for v in rows)
                yield row
            return
        w = isqrt(budget)
        for t in range(-w,w+1):
            yield from solve(i+1,tuple(x+t*y for x,y in zip(u,cols[i])),budget-t*t)
    assert len(cols)>=2
    yield from solve(1,tuple(unit*t for t in cols[0]),norm-unit*unit)


def direction(rows):
    data = orthogonal(rows)
    if not data:
        return
    n = data[1][1]
    g = gcd(*n)
    return tuple(x//g for x in n)

