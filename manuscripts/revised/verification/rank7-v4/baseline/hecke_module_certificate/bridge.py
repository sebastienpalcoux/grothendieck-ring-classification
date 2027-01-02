"""Two rank-two modules for the positive A3 Fibonacci Hecke category.

Exact path arithmetic over Z[1/2,t,i,z], with
t^4+t^2=1, i^2=-1, z^2=-3.  No numerical linear algebra.
"""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

@cache
def times(a, b):
    h = {}
    for (u, v, w), r in a:
        for (x, y, z), s in b:
            c = r*s*(-1)**((v+y)//2)*(-3)**((w+z)//2)
            k = (u+x, (v+y)%2, (w+z)%2)
            h[k] = h.get(k, 0)+c
    for j in (6, 5, 4):
        for y, z in product(range(2), repeat=2):
            c = h.pop((j,y,z), 0)
            if c:
                h[j-4,y,z] = h.get((j-4,y,z), 0)+c
                h[j-2,y,z] = h.get((j-2,y,z), 0)-c
    return E(h)


class E:
    """Sparse normal form with monomials t^a i^b z^c, a<4 and b,c<2."""

    def __init__(self, x):
        if isinstance(x, E):
            self.h = x.h
        elif isinstance(x, dict):
            self.h = tuple(sorted((k,v) for k,v in x.items() if v))
        else:
            self.h = (((0,0,0),F(x)),) if x else ()

    def __eq__(self, x):
        return self.h == E(x).h

    def __add__(self, x):
        d = dict(self.h)
        for k,v in E(x).h:
            d[k] = d.get(k,0)+v
        return E(d)

    __radd__ = __add__

    def __neg__(self):
        return E({k:-v for k,v in self.h})

    def __sub__(self, x):
        return self+-E(x)

    def __rsub__(self, x):
        return E(x)+-self

    def __mul__(self, x):
        return times(self.h, E(x).h)

    __rmul__ = __mul__

    def __pow__(self, n):
        return self*(self**(n-1)) if n else E(1)

    def bar(self):
        return E({k:(-1)**(k[1]+k[2])*v for k,v in self.h})

    def reduce(self):
        return sum(23**a*19**b*84**c*v.numerator*pow(v.denominator,-1,181)
                   for (a,b,c),v in self.h) % 181


t, i, z = [E({k:F(1)}) for k in ((1,0,0), (0,1,0), (0,0,1))]
r = 1+2*t**2
u = F(1,8)*(1-3*r+(1+r)*z)
m = F(1,2)*(1-z)
R = [[t**2,t],[t,-t**2]]
verts = (0,1)
pairs = list(product(verts, repeat=2))
neigh = ((1,),(0,1))


def dagger(a):
    return [[E(c).bar() for c in row] for row in zip(*a)]


def mm(a,b):
    assert len(a[0]) == len(b)
    col = list(zip(*b))
    return [[sum(x*y for x,y in zip(v,w)) for w in col] for v in a]


def diagonal(*v):
    return [[x if a==b else 0 for b in range(len(v))] for a,x in enumerate(v)]


def unitary(a):
    assert len(a) == len(a[0]) and mm(a,dagger(a)) == diagonal(*([1]*len(a)))


# X goes from the first copy to the second.  An X edge with endpoints j,k
# carries the label 0 if j=k, and 1 if the Fibonacci graph joins j to k.
def edge(j,k):
    return [a for a in verts if (j==k if a==0 else k in neigh[j])]


D = {(0,0):[[i]], (0,1):[[i]], (1,0):[[1]],
     (1,1):mm(mm(R,diagonal(-i,1)),R)}
gauges = {
    'a': D,
    'b': {p:diagonal(*(1 for h in edge(*p))) for p in pairs},
    'c': {p:mm(diagonal(*(u if h else 1 for h in edge(*p))),D[p]) for p in pairs}
}


@cache
def cell(s,j,k,l,h):
    # j --s--> k --X--> l    to    j --X--> h --s--> l.
    assert k in neigh[j] and l in neigh[h]
    def fib(a,b):
        if a != b:
            return 0
        return R[k][h] if a and j==l==1 else 1
    base = [[fib(a,b) for b in edge(j,h)] for a in edge(k,l)]
    return mm(mm(gauges[s][k,l],base),dagger(gauges[s][j,h]))


@cache
def paths(n,j,k):
    if n==0:
        return [(j,)] if j==k else []
    return [(j,)+v for h in neigh[j] for v in paths(n-1,h,k)]


def fibers(n,j,k):
    return ([(p,e) for l in verts for p in paths(n,j,l) for e in range(len(edge(l,k)))],
            [(q,e) for h in verts for q in paths(n,h,k) for e in range(len(edge(j,h)))])


@cache
def crossing(word,j,k):
    n = len(word)
    left,right = fibers(n,j,k)
    assert len(left)==len(right)

    def entry(p,x,q,y):
        w = None
        for h in reversed(range(n)):
            v = cell(word[h],p[h],p[h+1],q[h+1],q[h])
            w = v if w is None else mm(w,v)
        return w[x][y]

    return [[entry(p,x,q,y) for q,y in right] for p,x in left]


def braid(word,side,j,k):
    if word=='ac':
        if side==0:
            return ([[1]], [[m]], [[m]], [[-m*t**2,-t],[-t,m.bar()*t**2]])[2*j+k]
        return ([[-m]], [[-1]], [[-1]], [[t**2,m*t],[m*t,m.bar()*t**2]])[2*j+k]
    assert word in ('bab','bcb')
    a = [[(-1+i)*t**2,-i*t**3],[-i*t**3,(-1-i)*t**2]]
    b = [[i*t**4,t**2,(-1+i)*t**3],
         [t**2,-i*t**4,(-1-i)*t**3],
         [(-1+i)*t**3,(-1-i)*t**3,-t**6]]
    return ([[1]],a,dagger(a),b)[2*j+k]


def residual(word,target,family):
    n = len(word)
    for j,k in pairs:
        left,right = fibers(n,j,k)

        def amp(side,source):
            def entry(v,w):
                (p,x),(q,y) = v,w
                if x!=y or p[0]!=q[0] or p[-1]!=q[-1]:
                    return 0
                h = paths(n,p[0],p[-1])
                return family(side,p[0],p[-1],h.index(p),h.index(q))
            return [[entry(v,w) for w in source] for v in source]

        first = mm(amp(0,left), crossing(target,j,k))
        second = mm(crossing(word,j,k),amp(1,right))
        for row,col in zip(first,second):
            yield from (E(a)-b for a,b in zip(row,col))


def verify_braid(word,target):
    maps = {}
    for side,j,k in product(verts, repeat=3):
        a = braid(word,side,j,k)
        assert len(a)==len(paths(len(word),j,k))
        unitary(a)
        maps[side,j,k] = a
    for w in (word,target):
        for j,k in pairs:
            unitary(crossing(w,j,k))
    eq = list(residual(word,target,lambda s,j,k,x,y:maps[s,j,k][x][y]))
    assert all(a==0 for a in eq),word
    print(word,target,len(eq),'exact crossing entries')


def verify_distinct(word,target):
    """The linear intertwining system has full column rank already mod 181."""
    cols = {}
    for s,j,k in product(verts, repeat=3):
        n = len(paths(len(word),j,k))
        for x,y in product(range(n),repeat=2):
            key = (s,j,k,x,y)
            out = [a.reduce() for a in residual(word,target,lambda *h:int(h==key))]
            for p,v in cols.items():
                if out[p]:
                    out = [(a-out[p]*b)%181 for a,b in zip(out,v)]
            pivot = next(h for h,b in enumerate(out) if b)
            inv = pow(out[pivot],-1,181)
            cols[pivot] = [a*inv%181 for a in out]
    print(word,target,'full column rank',len(cols))
    return len(cols)


def main():
    assert t**4+t**2==1 and i**2==-1 and z**2==-3
    assert all(181%r for r in range(2,isqrt(181)+1))
    assert all(x.reduce()==0 for x in (E(23**4+23**2-1),E(19**2+1),E(84**2+3)))
    for s in gauges:
        for p in pairs:
            unitary(gauges[s][p])
            unitary(crossing(s,*p))
    for w,v in [('ac','ca'),('bab','aba'),('bcb','cbc')]:
        verify_braid(w,v)
    assert [verify_distinct(w,v) for w,v in
            [('a','b'),('a','c'),('b','c'),('ab','ba'),('bc','cb')]]==[6,6,6,14,14]


if __name__=='__main__':
    main()

