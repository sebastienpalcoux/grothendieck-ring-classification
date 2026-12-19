"""Izumi (arXiv:1512.04288v2), Theorem 8.7, (8.15) to (8.24).

All discrete labels use the trivial character, positive sign, ordinary
conjugation and the common scalar c=-i. Indices on b are r,s,t,u in
that order, with the first two upstairs. No orbit reductions are used.
"""

from itertools import product
from functools import lru_cache
from exact import algebra


def verify(k):
    assert k in (1, 2)
    root, radical = algebra(4)
    w = root(7)
    s = radical(7)
    t = radical(11 if k == 1 else 2)
    z = radical((7-s*t)/56 if k == 1 else (7-3*s)*(1+t)/112, imaginary=True)
    i = (1 + 2*(w + w**2 + w**4))*s/7
    c = -i
    assert i*i == -1 and c.bar() == i
    m = 7*k
    d = (7+s*t)/2 if k == 1 else 7+2*s*t
    di = (d-m)/7
    assert d*di == 1
    P, G = range(k), range(7)
    powers = [w**j for j in G]

    def W(j):
        return powers[j % 7]

    def a(g):
        return W(3*g*g)

    assert c**3 * sum(map(a, G)) == s
    for g, h in product(G, repeat=2):
        assert a(g+h)*W(g*h) == a(g)*a(h)

    def table(g):
        if not g:
            if k == 1:
                return [(s-t)/2]
            return [(s-2*t-1)/2, (s-2*t+1)/2, (1-i)/2, (1+i)/2]
        x, y = W(g*g)+W(-g*g), W(2*g*g)+W(-2*g*g)
        zc = z if g in (1, 2, 4) else -z
        if k == 1:
            return [(7*t-9*s + (7*t-s)*x + (7*t-5*s)*y)/28 + zc*(3+x+y)]
        st = s*t
        even = [(14+35*t-16*s+st, 14+7*t-8*s-3*st, 14+21*t-12*s-st),
                (-14-7*t-st, -14-7*t+3*st, -14+7*t+st),
                (-28+42*t-16*s-2*st, -28+14*t-8*s+6*st, -28+14*t-12*s+2*st),
                (8*st, 4*st, 28-8*st)]
        odd = [(3, 1, 1),
               (5-3*t+2*s-st, -1, 2-2*t+s-st),
               (10-6*t+4*s-2*st, 6-3*t+2*s-st, 3-t+s),
               (0, -4+3*t-2*s+st, -3+4*t-s+st)]

        def poly(row):
            return row[0]+x*row[1]+y*row[2]

        f, n, u, v = [poly(r)/56 + zc*poly(q) for r, q in zip(even, odd)]
        return [f, n, (u-i*v)/2, (u+i*v)/2]

    M = [table(g) for g in G]
    b = {}
    for r, j, t0, u in product(P, repeat=4):
        for g in G:
            entry = M[g][k*((r+t0) % k) + (r+j) % k]
            b[r,j,t0,u,g] = (0*w if (r+j+t0+u) % k else s*W(2*g*g)*entry/7)

    for r, j, t0, u in product(P, repeat=4):
        for g in G:
            B = b[r,j,t0,u,g]
            # (8.15), (8.21), (8.22), (8.23). (8.20) is vacuous.
            assert sum(W(g*h)*b[r,j,t0,u,h] for h in G) == s*c*a(g)*b[j,t0,r,u,g]
            assert B.bar() == a(g)*b[t0,j,r,u,-g % 7]
            assert B.bar() == a(g)*b[r,u,t0,j,-g % 7]
            assert B == b[t0,u,r,j,g]
            # Two Gram identities (8.18) and (8.19) on the same four free indices.
            rhs = (w**0)*int(r == t0 and j == u)/7 - di*int(g == 0 and r == j and t0 == u)
            assert sum(b[q,r,l,j,g].bar()*b[q,t0,l,u,g] for q,l in product(P,repeat=2)) == rhs
            assert sum(b[r,q,j,l,g]*b[t0,q,u,l,g].bar() for q,l in product(P,repeat=2)) == rhs
    for r, j in product(P, repeat=2):
        assert sum(b[q,r,q,j,0] for q in P) == -di*int(r == j)  # (8.16)
        assert sum(b[r,q,j,q,0] for q in P) == -di*int(r == j)  # (8.17)

    # Cache repeated products by coefficient index. A zero factor is
    # skipped. This does not remove any equation from the test.
    values = []
    index = {}
    for key, val in b.items():
        if val not in values:
            values.append(val)
        index[key] = values.index(val)

    @lru_cache(None)
    def first_two(x, y):
        return values[x].bar()*values[y]

    @lru_cache(None)
    def triple(x, y, z0):
        return first_two(x, y)*values[z0]

    count = 0
    for v, l, r, u, p, x in product(P, repeat=6):
        for h, j in product(G, repeat=2):
            left = 0*w
            for g,q,n,t0 in product(G,P,P,P):
                a1, a2, a3 = (v,l,q,n,g), (r,u,t0,n,(g+h)%7), (p,x,q,t0,(g+j)%7)
                if b[a1] != 0 and b[a2] != 0 and b[a3] != 0:
                    left += triple(index[a1], index[a2], index[a3])
            right = W(-h*j)*sum(b[p,y,v,r,j]*b[x,l,y,u,h] for y in P)
            if r == u and l == v and x == p:
                right -= c*di*s/7
            assert left == right, ("8.24", v,l,r,u,p,x,h,j)
            count += 1
    print(f"C7+{m}: all linear and Gram equations, {count} cubic equations")


def run():
    for k in (1, 2):
        verify(k)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
