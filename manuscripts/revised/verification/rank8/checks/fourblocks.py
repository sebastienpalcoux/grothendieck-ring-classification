"""Two distinct rational rows of codegree four in a positive center.
All arithmetic is integral or rational. Labels are A,B,P,P' followed
by four positions. A and B are in blocks 0 and 1 respectively.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt


def partitions(n, last=1):
    if not n:
        yield ()
    else:
        for i in range(last + 2):
            for p in partitions(n - 1, max(last, i)):
                yield (i,) + p


def columns(h, source):
    for tail in product(range(-2, 3), repeat=4):
        if sum(i*i for i in tail) > 7:
            continue
        outside = (sum(i for i, j in zip((1, 1)+tail, h[2:]) if j == a)
                   for a in range(2, max(h)+1))
        if any(outside):
            continue
        head = tuple(4*(a == source) -
                     sum(i for i, j in zip((1, 1)+tail, h[2:]) if j == a)
                     for a in (0, 1))
        x = head + (1, 1) + tail
        if any(abs(i) > 3 for i in head) or (head[0]-head[1]) % 2:
            continue
        gap = 8 + 2*x[source] - sum(i*i for i in x)
        if gap >= 0:
            yield x, gap


def allowed():
    for p in partitions(6):
        h = (0, 1) + p
        if p[0] > p[1] or tuple(sorted(p[2:])) != p[2:]:
            continue
        if p[0] == 1:   # swap A and B
            continue
        if min(h.count(0), h.count(1)) == 1:
            continue
        if p[0] != p[1] and any(h.count(i) == 2 and i in p[:2] for i in (0,1)):
            continue  # an isolated pair consisting of a four and one Perron row
        for (x, a), (y, b) in product(columns(h, 0), columns(h, 1)):
            if x[1] != y[0] or any((i-j) % 2 for i,j in zip(x,y)):
                continue
            d = 2*x[1] - sum(i*j for i,j in zip(x,y))
            if d*d > a*b:
                continue
            if not a+b:
                kernel = [(1, 0), (0, 1), (1, 1)]
            elif d*d == a*b:
                kernel = [(d, -a) if a else (1, 0)]
            else:
                kernel = []
            # sum of the five remaining masses (P,P' combined) is 1/2
            # and each is strictly positive.
            for r, s in kernel:
                rhs = 2*(r+s) - sum(r*x[i]+s*y[i] for i in (0,1))
                coeff = [2*(r*x[i]+s*y[i]) for i in range(3,8)]
                if not (min(coeff) < rhs < max(coeff) or min(coeff) == max(coeff) == rhs):
                    break
            else:
                yield h, x, y, (a,b,d)


def tables():
    same, split = set(), set()
    for h,x,y,slack in allowed():
        G = (x[0], x[1], y[1])
        tails = tuple(zip(x[4:], y[4:]))
        if G == (2,0,2) and slack == (0,0,0):
            assert all(h[i] < 2 for i in range(4,8) if 2 in (x[i],y[i]))
        if h[2] == h[3]:
            assert h[2] == 0
            if G in ((1,-1,3),(3,-1,3)):
                assert all(h[i] == (y[i] == 1) for i in range(4,8) if y[i])
            if G == (0,0,2):
                assert all(h[i] == (y[i] > 0) for i in range(4,8) if y[i])
            same.add((G, tuple(sorted(tails)), slack))
            continue
        # In the separated case we only need a second unbounded moving pair.
        # The remaining codegrees in the two four-blocks have valuation at least two.
        if x[0] % 2 and any(h[i] < 2 and not x[i]%2 for i in range(4,8)):
            continue
        for i,j in combinations(range(4,8), 2):
            if (x[i],y[i]) != (x[j],y[j]):
                continue
            k,l = (a for a in range(4,8) if a not in (i,j))
            if any(h[t] >= 2 and h.count(h[t]) == 1 and x[t]%2 for t in (k,l)):
                continue
            rem = tuple(sorted((x[t], y[t]) for t in (k,l)))
            if G == (1,1,1):
                assert h[i] == h[j] < 2 and h[k] == h[l] == 1-h[i]
            if slack in ((4,4,0),(2,2,0)):
                assert {h[k],h[l]} == {0,1}
            split.add((G, (x[i],y[i]), rem, slack))
    return same, split


def final_test():
    # B and g form a dyadic block, h is odd or shares with A.
    # Use exactly the two limiting projection estimates and Bessel.
    for g in range(12, 129, 16):
        bg = 1 + g//4
        for h in range(3, 2049):
            if h == 4 or isqrt(g*h)**2 != g*h:
                continue
            s = Q(1,4) - Q(3, 2*g) - Q(1, 2*h)
            w = s + Q(2,g)
            if s <= 0:
                continue
            J = isqrt(8*h)
            opts = (1,) if h%2 else range(-J, J+1)
            for bh in opts:
                if h%2 == 0 and (4+h-2*bh)%8:
                    continue
                d = 1 - Q(3*bg, 2*g) - Q(bh, 2*h)
                e = Q(bg, 2*g) - Q(bh, 2*h)
                if d*d/s + e*e/w + Q(bg*bg,g) + Q(bh*bh,h) > 8:
                    continue
                if d*d + e*e + 2*Q(bg,g)**2 + 2*Q(bh,h)**2 > 1:
                    continue
                for c in range(5,129):
                    if c%4 not in (0,1) or isqrt(c)**2 == c:
                        continue
                    if (s*s+w*w)*c > 1:
                        continue
                    if c%3 == 2:
                        if h == 3:
                            continue
                        # An inert 3 cannot pair a valuation-one row
                        # with a moving orbit.
                        if (g+h)%9 and any(t%9 in (3,6) for t in (g,h)):
                            continue
                    if c%2:
                        sig = 1 if c%8 == 5 else -1
                        modes = [(0,1,1),(2,sig,2),(4,sig,3)]
                    else:
                        modes = [(2,a,2) for a in (-1,1)]
                    if all(c*((a*s+b*d)**2 + (a*w+b*e)**2) <= C*C
                           for a,b,C in modes):
                        yield (c,g,h,bg,bh)


def run():
    same, split = tables()
    print("Four-columns in one Perron block")
    for row in sorted(same):
        print(*row)
    print("Four-columns with separated Perron labels and a moving pair")
    for row in sorted(split):
        print(*row)
    assert len(same) == 7 and len(split) == 9
    assert not list(final_test())
    print("Two fours, last rational test: empty")


if __name__ == "__main__":
    run()
