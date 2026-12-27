"""Pell and lattice tests for the four singles over a free involution."""

from itertools import combinations, product
from math import isqrt
from fractions import Fraction as Q
import pell
from quartic_field import ONE, Field, plus, minus, divide, Dimension, sphere
from quartic import intersect


def fields():
    for a in range(1, 8, 2):
        for b in range(a+2, 64, 2):
            if not pell.sqfree(b):
                continue
            s = pell.slots(a,b)
            if sum(map(pell.upper,s)) > 9995*pell.SCALE//10000:
                yield a,b


def length(K, A, M):
    """Construct H = 1 + u_1 u_2 + u_1 u_3 + u_2 u_3."""
    units = []
    for i,(a,d) in enumerate(zip(A,K.ds)):
        v = [16*a,0,0,0]
        v[i+1] = isqrt(256*(a*a-1)//d)
        assert v[i+1]**2*d == 256*(a*a-1)
        units.append(tuple(v))
    H = ONE
    for x,y in combinations(units,2):
        H = plus(H,K.mul(x,y))
    D = Dimension(K,H,M*M)
    assert D.s == 1
    return D


def frames(D):
    K = D.K
    def form(v,w):
        return D.trace(K.mul(v,w))
    rows = [ONE]+[divide(minus(y,ONE),2) for y in D.units]
    basis = intersect(K,rows,form)
    U = [u for u in sphere(basis,form)
         if not form(u,ONE) and K.sign(u)>0]
    for W in combinations(U,3):
        if any(form(x,y) for x,y in combinations(W,2)):
            continue
        n = [form(K.mul(x,x),y) for x,y in product(W,repeat=2)]
        r = form(K.mul(*W[:2]),W[2])
        if r%2 == 1 and not any(x%2 for x in n):
            yield W


def signs(D,W):
    """Test the three odd-part projection inequalities, up to a common sign."""
    for e,t in product((1,-1),repeat=2):
        u = tuple(x+e*y+t*z for x,y,z in zip(*W))
        v = D.K.mul(D.adj,u)
        assert v[0] == 0
        R = tuple(Q(d*x,8*D.n) for d,x in zip(D.K.ds,v[1:]))
        if all(4*a*a <= (d & -d) for a,d in zip(R,D.K.ds)):
            yield tuple(map(str,R))


def run():
    count = 0
    passed = []
    for a,b in fields():
        params = pell.slots(a,b)
        K = Field(tuple(map(pell.disc,params)))
        for A in pell.intersections(params,second=True):
            count += 1
            for l in pell.candidates(params,A,second=True):
                M,m = divmod(4*(1+sum(x*y for x,y in combinations(A,2))),l)
                print("Second Pell",a,b,A,l, end=" ")
                if m or M%isqrt(K.disc) or M%32:
                    print("determinant excluded")
                    continue
                D = length(K,A,M)
                W = list(frames(D))
                results = [s for w in W for s in signs(D,w)]
                print("frames",len(W),"sign tests passed",results)
                if results:
                    passed.append((a,b,l,D,W))
    survivors = [(a,b,l) for a,b,l,D,W in passed]
    print(f"Second Pell: {count} triples through 2^{pell.BITS}, surviving",survivors)
    assert survivors == [(1,3,3)]
    _,_,_,D,W = passed[0]
    assert D.K.ds == (8,24,12) and D.w == (1152,384,224,320)
    coeff = [Q(d*x,8*D.n) for d,x in zip(D.K.ds,D.adj[1:])]
    assert coeff == [0,-1,-1]
    assert len(W) == 1 and list(signs(D,W[0])) == [('0','1','0')]
    print("Second Pell: 16H in the radical basis",D.w)
    print("Second Pell: basis of the complement, scaled by 16",W[0])
    print("Second Pell: coefficients at 8, 24, 12",tuple(map(int,coeff)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
