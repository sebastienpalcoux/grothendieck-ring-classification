"""Check the D column of both lists by real-root certificates.

For each TeX expression return a rational polynomial whose largest
root is the stated value. All conjugate products below run over the
indicated signs, independently. No numerical evaluation is used.
"""
from itertools import product
from functools import lru_cache
from fractions import Fraction as Q
from exact import algebra


def multiply(f, g):
    h = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            h[i+j] += a*b
    return h


def rational_product(factors):
    h = [1]
    for g in factors:
        h = multiply(h, g)
    p = []
    for a in h:
        if type(a) in (int, Q):
            p.append(Q(a))
        else:
            assert not any(any(k) for k in a.p)
            p.append(Q(sum(a.p.values()), a.d))
    return [y/p[-1] for y in p]


def sine(j, q):
    # In u=1/x put v=2-j*q*u.  The equation z^j+z^(-j)=2,
    # z+1/z=v, gives x=j*q/(4 sin^2(pi*k/j)), k=1,...,j-1.
    # Its largest root is q*L_j. Remove u=0 and reverse.
    a, b = [2], [2, -j*q]
    for _ in range(1, j):
        c = multiply(b, [2, -j*q])
        for i, w in enumerate(a):
            c[i] -= w
        a, b = b, c
    assert b[0] == 2
    return b[:0:-1]


@lru_cache(None)
def targets():
    cyclo, sqrt = algebra(13)
    w = cyclo(7)
    v, z, y, d, c, b = (sqrt(j) for j in (2, 3, 5, 13, 7, 53))
    s17, s77 = sqrt(17), sqrt(77)
    signs = (1, -1)
    phis = [(1+j*y)/2 for j in signs]
    # With p=phi or 1-phi, the two t's solve t^2=1+p^2*t.
    discs = [sqrt(p**4+4) for p in phis]
    he = [sqrt(2*(2+p)) for p in phis]
    rows = {}

    def value(label, root):
        rows.setdefault(label, []).append([-root, 1])

    for i, j in product(signs, repeat=2):
        p = (1+i*y)/2
        n = 2+p
        B, C = (21+3*j*z*c)/2, 24+12*j*z
        L, h = 8+4*j*v, (39+9*j*d)/2
        Y = p**3+j*p*he[signs.index(i)]
        x = p**6+3*j*v*p**3
        t = (p**2+j*discs[signs.index(i)])/2
        e = n*(1+t*t)
        for label, root in [
                ('nL_8', n*L), ('nh', n*h), ('nB_3', n*B),
                ('nB_6', n*C), ('2n(1+x^2)', 2*n*(1+x*x)),
                ('2n(1+y^2)', 2*n*(1+Y*Y)),
                ('2e', 2*e), ('ne', n*e), ('e^2/n', n*(1+t*t)**2),
                ('D_*', 144+96*i*v+80*j*z+56*i*j*v*z),
                (r'112+28\sqrt{14}', 112+28*i*j*v*c),
                (r'120+36\sqrt{10}', 120+36*i*j*v*y),
                ('B_3B_6/3', B*(24+12*i*z)/3)]:
            value(label, root)

    for i in signs:
        n = (5+i*y)/2
        B, C = (21+3*i*z*c)/2, 24+12*i*z
        L = 8+4*i*v
        for label, root in [
                ('2L_8', 2*L), ('L_8^2/2', L**2/2),
                ('2n^2', 2*n**2), ('n^3', n**3), ('3n^3', 3*n**3),
                ('5(3n-3)^2', 5*(3*n-3)**2),
                ('2h', 39+9*i*d), ('2B_3', 2*B), ('2B_6', 2*C),
                ('B_3^2/3', B*B/3), ('B_6^2/3', C*C/3),
                (r'40+16\sqrt5', 40+16*i*y),
                (r'100+40\sqrt5', 100+40*i*y),
                (r'96+64\sqrt2', 96+64*i*v),
                (r'136+32\sqrt{17}', 136+32*i*s17),
                (r'n(20+8\sqrt5)', n*(20+8*i*y)),
                (r'7(53+7\sqrt{53})/2', 7*(53+7*i*b)/2),
                (r'(77+7\sqrt{77})/2', (77+7*i*s77)/2),
                (r'120+48\sqrt5', 120+48*i*y),
                (r'540+240\sqrt5', 540+240*i*y),
                (r'560+392\sqrt2', 560+392*i*v),
                (r'896+336\sqrt7', 896+336*i*c)]:
            value(label, root)
        for k in (4, 6, 10, 12):
            value(str(k)+'n', k*n)
        rows.setdefault('nL_9', []).append(sine(9, n))

    for i in range(1, 4):
        value('14r^2', 14*(1+w**i+w**(7-i))**2)
    for j in (16, 17):
        rows['L_{%d}' % j] = [sine(j, 1)]
    rows['2L_9'] = [sine(9, 2)]
    rows['L_{26}/2'] = [sine(26, Q(1, 2))]
    rows[r'D_{\rm EH}'] = [[-21125, 8450, -585, 1]]
    rows[r'D_{56}'] = [[-56**3, 19*56**2, -83*56, 1]]
    for j in signs:
        value(r'2340+648\sqrt{13}',2340+j*648*d)
    return {k: rational_product(f) for k, f in rows.items()}
