"""Check the two inputs of Izumi's orbifold construction.

Use B=4b and the unnormalized Fourier sum of the manuscript. Check every
translation in the original group, after inverting the partial transform.
"""

from itertools import product
from exact import algebra


def verify(cyclic):
    root, radical = algebra(3)
    w = root(32)
    t = radical(5)
    powers = [w**k for k in range(32)]

    def W(k):
        return powers[k % 32]

    i, h = W(8), W(4)+W(-4)
    assert h*h == 2 and i*i == -1
    beta = 2-t
    assert beta*(8+4*t) == -4
    if cyclic:
        name = "C16"
        c = W(4)
        v = (3-t)*(h-1)/2
        r = radical(1-v*v)
        A, P = 3-t+2*i*v, 1-t+2*i*r
        C = -r*(1+h)*(t-1)*(1-i*(h-1))
        qp = -4+3*h+2*t-h*t+(1-2*h+t)*r
        qm = -4+3*h+2*t-h*t-(1-2*h+t)*r
        M = [[A, P.bar(), A.bar(), P],
             [W(4)*P.bar(), W(-1)*P.bar(), W(-2)*qp, W(5)*qm],
             [W(4)*A, W(-6)*qm, C, W(-14)*qp],
             [W(4)*P, W(13)*qp, W(14)*qm, W(-9)*P]]
        G = list(range(16))
        H = set(range(0, 16, 4))
        xa = 2

        def pos(j, k):
            return j+4*k

        def add(x, y):
            return (x+y) % 16

        def a(x):
            return W(-3*x*x)

        def chi(x, y):
            return W(6*x*y)
    else:
        name = "C4xC4"
        c = W(0)
        r = radical((t-1)/2)
        f = 1-t
        X = -2*(r+i)
        Y, Z = W(4)*X, -W(4)*f
        M = [[4+f, f, f, f], [f, Y, X, Z],
             [f, X, -f, -X.bar()], [f, Z, -X.bar(), -i*Y.bar()]]
        G = list(product(range(4), repeat=2))
        H = set(product((0, 2), repeat=2))
        xa = (1, 1)

        def pos(j, k):
            return ((j+k) % 4, k)

        def add(x, y):
            return ((x[0]+y[0]) % 4, (x[1]+y[1]) % 4)

        def a(x):
            return W(12*(x[0]**2-x[1]**2))

        def chi(x, y):
            return W(8*(x[0]*y[0]-x[1]*y[1]))

    assert H == {x for x in G if all(chi(x,y) == 1 for y in H)}
    assert all(a(x) == chi(x,xa) for x in H)
    assert xa not in H and add(xa,xa) in H
    assert c**3*sum(map(a, G)) == 4
    for x, y in product(G, repeat=2):
        assert a(add(x,y))*chi(x,y) == a(x)*a(y)
    xi = chi(pos(1,0), pos(0,1))
    B = {pos(j,k): sum(xi**((-p*k)%4)*M[j][p] for p in range(4))/4
         for j,k in product(range(4), repeat=2)}
    assert set(B) == set(G) and B[G[0]] == beta
    for x in G:
        neg = next(y for y in G if add(x,y) == G[0])
        assert B[x].bar() == a(x)*B[neg]
        assert sum(chi(x,y)*B[y] for y in G) == 4*c*a(x)*B[x]
        assert B[x]*B[x].bar() == 1+4*beta*int(x == G[0])

    # (9.5) multiplied by 64, with no orbit reductions.
    pair = {(x,y): B[x]*B[y] for x,y in product(G,repeat=2)}
    for h, k in product(G, repeat=2):
        left = sum(pair[add(x,h),add(x,k)]*B[x].bar() for x in G)
        right = 4*chi(h,k).bar()*B[h]*B[k]+4*c*beta
        assert left == right, ("9.5", name, h, k)
    print(f"{name}+16: subgroup, linear and norm tests, {len(G)**2} cubic equations")


def run():
    for cyclic in (True, False):
        verify(cyclic)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
