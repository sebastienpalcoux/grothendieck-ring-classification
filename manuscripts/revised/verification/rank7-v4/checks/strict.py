"""Strict weak integrality in rank seven, using the neutral center.

Input: simple dimensions and multiplication, ranks five and six only.
The dimension of each induction summand is recovered from multiplication.
"""
from collections import Counter
from itertools import combinations_with_replacement as cwr, product
from math import isqrt, prod
from common import HERE, json, dot
from small_integral import psd


def choices(N, m):
    for s in range(2,N//m+1):
        if N % s or any(not s % (p*p) for p in range(2,isqrt(s)+1)):
            continue
        for a in cwr(range(1,isqrt(N//s)+1), m):
            if s*dot(a,a) == N:
                yield s, a


def actions(d, R, s, a):
    if len(a) == 1:
        yield None
        return
    assert len(a) == 2
    n = len(d)
    I = range(n)
    b = dot(a,a)
    # A one-dimensional orthogonal complement to the Perron line.
    for lam0 in product(*(range(-q,q+1) for q in d[1:])):
        lam = (1,)+lam0
        if dot(d,lam):
            continue
        if any(dot(R[i][j],lam) != lam[i]*lam[j] for i,j in product(I,repeat=2)):
            continue
        good = True
        for x,i,j in product(I,range(2),range(2)):
            m = b*lam[x]*(i==j)+(d[x]-lam[x])*a[i]*a[j]
            if m < 0 or m % b or d[x]*(m//b) > s*a[i]*a[j]:
                good = False
                break
        if good:
            yield lam


def spectrum(G,N):
    """Characteristic polynomial via Newton identities, roots among divisors."""
    I = range(len(G))
    U = [[int(i == j) for j in I] for i in I]
    coeff, powers = [1], []
    for a in I:
        U = [[sum(U[i][k]*G[k][j] for k in I) for j in I] for i in I]
        powers.append(sum(U[i][i] for i in I))
        num = -dot(coeff,reversed(powers))
        assert not num % (a+1)
        coeff.append(num//(a+1))
    dims = []
    for f in range(1,N+1):
        if N % f:
            continue
        while len(coeff) > 1:
            q = [1]
            for c in coeff[1:]:
                q.append(c+f*q[-1])
            if q[-1]:
                break
            dims.append(N//f)
            coeff = q[:-1]
    assert coeff == [1] and len(dims) == len(G) and sum(dims) == N
    dims.remove(1)
    return sorted(dims)


def gram(d,R,lam):
    I = range(len(d))
    G = [[sum(R[i][l][k]*R[j][l][k] for k,l in product(I,repeat=2))
          for j in I] for i in I]
    K = [[d[i]*d[j]+(lam[i]*lam[j] if lam else 0) for j in I] for i in I]
    return G,K


def pair(d,R,lam):
    I = range(len(d))
    N = dot(d,d)
    G,K = gram(d,R,lam)
    dims = spectrum(G,N)
    G[0][0] -= 1
    K[0][0] -= 1
    ub = [N]+[N*d[i]*(d[i]+1)//(3*d[i]+1) if R[i][i][0] else N*d[i]//3
              for i in I[1:]]

    def rows(b,first,cap):
        def generate(prefix,rem):
            j = len(prefix)
            if j == len(d):
                if rem == 0:
                    yield prefix
                return
            for x in range(min(cap[j], rem//d[j])+1):
                yield from generate(prefix+(x,), rem-x*d[j])
        yield from generate((first,), b-first)

    def feasible(g,k):
        return (min(min(row) for row in g+k) >= 0 and
                all(psd([[g[i][j]+e*k[i][j] for j in I] for i in I])
                    for e in [1,-1]))

    def visit(F, g, k, limit):
        if not F:
            return () if not any(g[0]+k[0]) else None
        b, fixed = F[0]
        for v in rows(b,1,g[0]):
            for w in ([v] if fixed else rows(b,0,k[0])):
                u = [b*(v[i]+(0 if fixed else w[i])) for i in I]
                if any(x>y for x,y in zip(u,limit)):
                    continue
                f = 0 if fixed else 1
                g1 = [[g[i][j]-v[i]*v[j]-f*w[i]*w[j] for j in I] for i in I]
                k1 = [[k[i][j]-v[i]*w[j]-f*w[i]*v[j] for j in I] for i in I]
                if not feasible(g1,k1):
                    continue
                tail = visit(F[1:],g1,k1,[x-y for x,y in zip(limit,u)])
                if tail is not None:
                    return ((b,fixed,v,w),)+tail
        return None

    for extra in (sorted(set(dims)) if lam else [None]):
        F = []
        B = list(dims)
        if extra is not None:
            B.remove(extra)
            F.append((extra, True))
        F.extend((b,False) for b in B)
        found = visit(F,G,K,ub)
        if found is not None:
            return found


def verify():
    data = json.loads((HERE/'lower.json').read_text())
    counts = Counter()
    kept = []
    for name,(d,R) in data.items():
        I = range(len(d))
        N = dot(d,d)
        assert d[0] == 1 and all(dot(R[i][j],d) == d[i]*d[j]
                               for i,j in product(I,repeat=2))
        if any(R[i][j] != R[j][i] for i,j in product(I,repeat=2)):
            assert name == '6.1.14' # S3, excluded by Tambara-Yamagami
            continue
        for s,a in choices(N,7-len(d)):
            counts['profiles'] += 1
            # Global Theorem 1.1 with D = 2N suffices.
            if any(4*N*N % (s*x*x) for x in a):
                print('Fails divisibility',name,s,a)
                continue
            counts['BPS'] += 1
            for lam in actions(d,R,s,a):
                counts['actions'] += 1
                found = pair(d,R,lam)
                print(name,N,s,a,lam,'pairing',bool(found))
                if found is not None:
                    kept.append((name,s,a,lam))
    print('Totals', dict(counts))
    print('Kept', kept)
    assert counts == {"profiles":19,"BPS":17,"actions":18}
    assert kept == [("5.10",7,(1,1),(1,-1,0,0,0)), ("6.1.4",3,(2,),None),
                    ("6.1.6",6,(1,),None), ("6.1.21",3,(2,),None)]


if __name__ == '__main__':
    verify()
