"""Cubic dimension field and five rational codegrees, small conductors.

All tests are necessary conditions proved in the text. The output of
the last step is two based rings, without a categorification assertion.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt

from cubic import Cubic, divisors
from cubichigh import above, fives, indicator_lists, rec


def tail_ok(c, F, b):
    s = rec(F)
    t = 1-sum(x/f for x,f in zip(b,F))
    slack = Q(1,1000)
    if t*t+3*sum((x/f)**2 for x,f in zip(b,F))>1+slack:
        return False
    for a,k in ((2,4),(-2,3)):
        u = 1+t+a*s
        if u*u+3*sum(((x+a)/f)**2 for x,f in zip(b,F))>k*u+slack:
            return False
    for m in (-4,-2,0,1,2,3,4,5,6,8,12):
        r = Q(m,2)
        bound = 2*above(max(r*r-r+1,r*r/4+r/2+1,Q(1))/c)
        if abs(t+r*s)>bound+slack:
            return False
    return True


def tails(c):
    bound = 2*above(Q(3,c))+Q(1,10**5)
    for f in (4,6,7):
        for g in range(max(6,f),16):
            for h in range(g,1000):
                F = (f,g,h)
                s = rec(F)
                if s>=Q(621,1000):
                    break
                M = s*s+3*sum(Q(1,k*k) for k in F)
                assert M<Q(3,4)
                if max(3*M+s-1,6*s-3+2*(1-s)**2/(1-M))>bound:
                    continue
                for b in indicator_lists(F):
                    if tail_ok(c,F,b):
                        yield F,b


def spectra(c):
    K = Cubic(c)
    count = 0
    for Z,A,B,C,g in K.shapes(550):
        count += 1
        for L in divisors(g):
            if L<=A or L%2 or L**3%(C*c*c) or (L-A)*L**2<5*C*c*c:
                continue
            if c*(A*A-3*B)>L*L:
                continue
            a = L//(K.p if C>1 else 1)
            divs = sorted(d for d in divisors(a) if d>=4)

            def fill(rest,F):
                m = 5-len(F)
                for f in divs:
                    if F and (f<F[-1] or f==4):
                        continue
                    k = L//f
                    if k>rest or m>1 and k==rest:
                        continue
                    if m*k<rest:
                        break
                    if m==1:
                        assert k==rest
                        yield F+(f,)
                    else:
                        yield from fill(rest-k,F+(f,))

            for F in fill(L-A,()):
                h = max(f&-f for f in F)
                if sum(f%h==0 for f in F)%2==0 or (L//h)%2==0:
                    continue
                if 5 in F and F not in fives():
                    continue
                yield Z,L,F
    print(f"Cubic positive, c={c}: {count} elements above the trace cutoff")


# Symmetric 3 by 3 matrices in upper-triangle order.
def det(A):
    a,b,c,d,e,f = A
    return a*d*f+2*b*c*e-a*e**2-d*c**2-f*b**2


def adj(A):
    a,b,c,d,e,f = A
    return (d*f-e**2,c*e-b*f,b*e-c*d,a*f-c**2,b*c-a*e,a*d-b**2)


def outer(v):
    a,b,c = v
    return (a*a,a*b,a*c,b*b,b*c,c*c)


def psd(A):
    return min(A[0],A[3],A[5],det(A),adj(A)[0],adj(A)[3],adj(A)[5])>=0


def sub(A,B):
    return tuple(x-y for x,y in zip(A,B))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def ellipsoid(A,L):
    a,b,c,d,e,f = A
    m,k = a*d-b*b,a*e-b*c
    t = isqrt(L*m//det(A))
    for z in range(-t,t+1):
        # (m*y+k*z)^2 <= a*(L*m-det(A)*z^2)
        l = isqrt(a*(L*m-det(A)*z*z))
        for y in range(-((l+k*z)//m),(l-k*z)//m+1):
            x0 = b*y+c*z
            h = isqrt(x0*x0+a*(L-d*y*y-2*e*y*z-f*z*z))
            for x in range(-((x0+h)//a),(h-x0)//a+1):
                yield x,y,z


def columns(K,Z,L):
    basis = [K.one,K.r,K.U]
    H = tuple(K.tr(K.mul(Z,K.mul(u,v))) for i,u in enumerate(basis)
              for v in basis[i:])
    d = det(H)
    assert not any(L*u%d for u in adj(H))
    M = sub(tuple(L*u//d for u in adj(H)),outer(K.one))
    C = K.norm(Z)
    assert not any(x*L%C for x in K.adjoint(Z))
    D = tuple(x*L//C for x in K.adjoint(Z))
    z1 = K.sigma(Z)
    diff = [sub(z1,Z),sub(K.sigma(z1),Z)]

    def keep(v):
        if v[1:]==(0,0) and v[0]<2:
            return False
        if not psd(sub(M,outer(v))):
            return False
        w = K.mul(v,v)
        for z in diff:
            if K.tr(K.mul(z,v))<0:
                return False
            for u in (v,w,K.mul(w,v)):
                if K.tr(K.mul(z,u))%L:
                    return False
        return all(x%K.norm(v)==0 for x in K.mul(D,K.adjoint(v)))

    X = [v for v in ellipsoid(H,L) if keep(v)]
    return M,sorted(X,key=lambda x:-max(map(abs,x)))


def gramlists(M,X):
    def recurs(A,i,n):
        if not n:
            if not any(A):
                yield ()
            return
        if not psd(A) or n<3 and det(A)>0 or n==1 and any(adj(A)):
            return
        for j in range(i,len(X)):
            v = X[j]
            if max(map(abs,v))**2*n<max(A[0],A[3],A[5]):
                break
            for w in recurs(sub(A,outer(v)),j,n-1):
                yield (v,)+w
    yield from recurs(M,0,7)


def rational_rows(n):
    b = isqrt(n-1)
    for x in product(range(-b,b+1),repeat=7):
        if dot(x,x)==n-1:
            yield (1,)+x


def orthogonal(x,d):
    return not any(dot(x,[v[j] for v in d]) for j in range(3))


def complete(bases):
    R = {n:list(rational_rows(n)) for n in (4,8)}
    K = Cubic(7)
    Z = (1,4,4)
    for Y in bases:
        d = (K.one,)+Y
        four = [x for x in R[4] if orthogonal(x,d) and
                all((v[0]-t)%2==0 for v,t in zip(d,x))]
        pairs = [(a,b) for a,b in combinations(range(8),2) if d[a]==d[b]]
        assert len(pairs)<=1 and not (four and pairs)
        for G in combinations([x for x in R[8] if orthogonal(x,d)],3):
            if any(dot(u,v) for u,v in combinations(G,2)):
                continue
            # The last one or two rows are determined by completeness.
            t = tuple(56*(j==0)-K.tr(K.mul(Z,v))-7*sum(x[j] for x in G)
                      for j,v in enumerate(d))
            for x in four:
                if any(dot(x,v) for v in G):
                    continue
                y = tuple(r-14*a for r,a in zip(t,x))
                if any(c%2 for c in y):
                    continue
                yield "real", (d,G,x,tuple(c//2 for c in y))
            for a,b in pairs:
                if any(x[a]!=x[b] for x in G) or any(c%8 for c in t):
                    continue
                U = tuple(c//8 for c in t)
                V = tuple(int(j==a)-int(j==b) for j in range(8))
                yield "pair", (d,G,U,V)


def tensor(kind,data):
    K = Cubic(7)
    Z = (1,4,4)
    d,G,U,V = data
    assert kind in ("real","pair")
    def entry(a,b,c):
        if kind=="pair" and V[c]:
            c = V.index(-V[c])
        t = K.tr(K.mul(Z,K.mul(d[a],K.mul(d[b],d[c]))))
        t += 7*sum(x[a]*x[b]*x[c] for x in G)
        if kind=="pair":
            t += 2*(U[a]*U[b]*U[c]-7*(U[a]*V[b]*V[c]+V[a]*U[b]*V[c]+V[a]*V[b]*U[c]))
        else:
            t += 14*U[a]*U[b]*U[c]+2*V[a]*V[b]*V[c]
        assert t>=0 and t%56==0
        return t//56
    return [[[entry(a,b,c) for c in range(8)] for b in range(8)] for a in range(8)]


def candidates():
    M,X = columns(Cubic(7),(1,4,4),56)
    for kind,data in sorted(complete(gramlists(M,X)),reverse=True):
        yield kind,tensor(kind,data)


def run():
    for c in (7,9,13,19):
        R = list(tails(c))
        assert all(6 in F and all(x==(0 if f==4 else 1 if f%2 else 2)
                                  for f,x in zip(F,b)) for F,b in R)
        print(f"Cubic tail {c}: {[F for F,b in R]}")
        K = Cubic(c)
        T = list(spectra(c))
        for Z,L in sorted(set((z,l) for z,l,f in T)):
            G = sorted(f for z,l,f in T if z==Z and l==L)
            if c==13:
                assert G==[(4,8,8,10,16)]
                print(f"  {Z}, L={L}: {G} fails at five")
                continue
            M,X = columns(K,Z,L)
            B = list(gramlists(M,X))
            print(f"  {Z}, L={L}: {len(G)} spectra, {len(X)} columns, {len(B)} multisets")
            if B:
                assert c==7 and Z==(1,4,4) and L in (28,56)
                print(f"    {G}")
    result = list(candidates())
    assert [a for a,b in result]==["real","pair"]
    for kind,N in result:
        print(f"Cubic candidate {kind} has maximum multiplicity {max(max(map(max,X)) for X in N)}")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
