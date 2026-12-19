"""Large supplementary pair. The golden field and two rational codegrees.
All cutoffs concern formal codegrees. Tests on radicals use upper enclosures.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import lcm
from golden import choices, data, pairs, root, LIMITS, unit
from sphgold import options
from pularge import gs, static, H3


def fg(B=1999):
    for f in range(4, 31):
        for g in gs(f, B):
            if (f == g or static(f, g)) and (f, g) not in ((4, 4), (6, 6)):
                yield f, g


@cache
def statics(f, g):
    O = []
    for z, c, cost, A in options(f, g):
        if f == g:
            A = Q(A, 2)
        B = (z - Q(A, f))*g
        if f == 4 and A not in (0, 2):
            continue
        if f != g and f % 4 == 2 and z != Q(1, f)+Q(1, g):
            continue
        if (f, g, A) == (4, 5, 2):
            continue
        O.append((z, c, cost, A, B))
    return O


@cache
def source(bound):
    return [(H, *data(H), root(2*(1-data(H)[1]**2)/5)) for H in pairs(bound)]


def scalar(N=10**6, bound=250):
    E = Q(2, N)
    for f, g in fg():
        x = 1 - Q(1, f) - Q(1, g)
        O = statics(f, g)
        if not O:
            continue
        zmax = max(z for z, *_ in O)
        assert 4*x+1-zmax >= Q(11, 4)
        for H, v, d, iv, lim in source(bound):
            r = x-v
            if r <= 0 or r > 2*E + lim:
                continue
            if 4*x+1-zmax > root(Q(27, 5))+8*(iv+E)+2*root(8*(iv+E)):
                continue
            for q, b, c, _ in choices(H):
                if c > 8 or q*q > 1:
                    continue
                G = 9-(4*d+b)**2
                if 4*r+1-zmax-q > root(2*G/5)+8*E+2*root((8-c)*E):
                    continue
                for z, o, m, A, B in O:
                    R, Y = 8-c-o, 1-z-q
                    if R < 0 or q*q+m > 1 or 2*(1-q*q-m) < Y*Y or R*r < Y*Y:
                        continue
                    for j, C in LIMITS[::-1]:
                        G = C*C-(j*d+b)**2
                        if G < 0 or abs(j*r+Y) > root(2*G/5)+2*j*E+2*root(R*E):
                            break
                    else:
                        yield H, f, g, A, B, q, b, q*q+m


def lucas(j):
    a, b = unit(j)
    return 2*a+b


def bound3():
    # For K>=4 the odd j in {K,K+1} is >=5, m positive even.
    assert lucas(20)//lucas(4) > 392 and lucas(18)//lucas(2) > 392
    for J in (2, 10, 50, 98):
        for j in (5, 7):
            assert 4*J % (lucas(2*j)//lucas(2))
        assert 4*J % lucas(9)
    assert lucas(15) > 392


def run():
    U = list(scalar())
    print("Large supplementary pair, scalar choices", len(U))
    assert len(U) == 687
    cases = Counter()
    short = {0: set(), 2: set()}
    for H, f, g, A, B, q, b, m in U:
        h, a = H
        if g == 5:
            cases['five'] += 1
            if h % 2 and a % 5 and H != H3:
                assert H in ((1, 4), (1, 6), (1, 8))
                assert 8*lcm(a, f, g)//5 <= 192
        elif f == 5:
            cases['five with larger partner'] += 1
            if H != H3:
                assert H == (1, 4) and g in (16, 20) and q == Q(1, 2)
        elif f == 8:
            assert g == 8 and H in (H3, (1, 4)) and A == 3
            cases['eight'] += 1
        elif f == 10:
            assert g == 10 and H == H3 and A == 4
            cases['ten'] += 1
        elif f == 4 and H == H3:
            cases['short'] += 1
            if (g % 3 and 3*B*B <= g*g and
                    Q(7, 3)-Q(A, 4)-(4+B)/g <= root(Q(8, 3))+Q(81, 10000)):
                short[A].add((g, B))
        elif f == 4 and H == (1, 4):
            cases['two nontrivial residues'] += 1
            if q != Q(1, 2):
                assert q in (0, 1) and m == 1
            elif A == 0:
                assert (g, B) in ((16, 6), (16, 8), (20, 10))
        elif f == 4 and H == (3, 6):
            cases['saturation'] += 1
            assert q == 0 and m == 1
        elif f == 4 and H in ((1, 6), (2, 10)):
            cases['exterior'] += 1
            assert abs(q)-abs(b)*root(Q(1, 5)) >= Q(1, 10) or (
                abs(b)*Q(4472, 10000)-abs(q) >= Q(1, 10))
        else:
            cases['nine'] += 1
            assert (f, g, A) == (4, 9, 2)
            assert H in ((2, 20), (3, 5), (3, 7), (3, 8))
            if H == (2, 20):
                assert (q, b) == (Q(3, 5), 0)
    print("  groups", sorted(cases.items()))
    assert short[0] == {(16, 8), (20, 10)}
    assert sorted(set(g for g, B in short[2])) == [16, 20, 25, 64, 80, 100, 196]
    print("  short pair, fours of evaluation zero and two", len(short[0]), len(short[2]))
    bound3()


if __name__ == '__main__':
    run()
