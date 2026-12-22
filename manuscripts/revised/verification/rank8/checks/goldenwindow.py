"""Both moving pairs large, discriminant five. Scalar inequalities
shared by the two cases, with and without a codegree five.
"""
from fractions import Fraction as Q
from functools import cache

from golden import LIMITS, root
from goldstatic import fields
from threefixed import single, static_data

N = 10**8
E = Q(801, 10**6)
Y = 3*root(Q(2, 5))+E
Z = Q(579, 1000)


def base(five):
    for f in range(4, 10):
        for g in range(max(f, 5), 19):
            if five != (5 in (f, g)):
                continue
            for h in range(g, 121):
                a = (f, g, h)
                x = 1-sum(Q(1, v) for v in a)
                if x-Q(1, h) > Z:
                    break
                if a.count(5) >= 3 or five and not h % 25:
                    continue
                yield a, x


def initial(a, x):
    for b in static_data(a):
        if 5 in a and a[0] == 4 and b[0]:
            continue
        if 2*sum((Q(r, v))**2 for v, r in zip(a, b)) > 1 or sum(Q(r*r, v) for v, r in zip(a, b)) > 8:
            continue
        yield 4*x+1-sum(Q(r, v) for v, r in zip(a, b)), b


def heads(five):
    for a, x in base(five):
        if x-Q(1, 1024) > Z:
            continue
        for t, b in initial(a, x):
            if t > Y+Q(4, 1024)+root(Q(8, 1024)):
                continue
            if a != (4, 6, 6):
                assert len(set(a)) == 3
                shift = sum((r-1)/g for r, g in zip(b, a) if g % 4 == 2)
                assert abs(shift) > Q(1, 1024)+root(Q(8, 1024))
            yield a, b


def valid(fs, x, b):
    t = 1-sum(Q(r, v) for v, r in zip(fs, b))
    if 5 in fs and fs[0] == 4 and b[0]:
        return False
    if 4*x+t > Y or 2*sum((Q(r, v))**2 for v, r in zip(fs, b))+t*t/2 > 1:
        return False
    if sum(Q(r*r, v) for v, r in zip(fs, b))+t*t/x > 8:
        return False
    return all(abs(h*x+t) <= C*root(Q(2, 5))+E for h, C in LIMITS)


@cache
def coarse(five):
    assert Q(5, 2)+2*(Q(4, 121)+root(Q(8, 121))) < 5-Y
    assert (Y-1+root(Q(2)))/4 < Z
    print("  possible initial records above 1024", len(list(heads(five))))
    triples = set()
    for f in range(4, 10):
        for g in range(max(6, f), 121):
            if five != (f == 5):
                continue
            x = 1-Q(1, f)-Q(3, g)
            if x > Z:
                break
            t = (f, g, g, g)
            if any(valid(t, x, b) for b in static_data(t)):
                triples.add(g)
    assert triples <= {6, 7, 8, 9, 10, 12}
    out = []
    for a, x in base(five):
        pre = list(initial(a, x))
        hi = min((t for t, b in pre), default=10)
        for l in range(a[2], 1025):
            if x-Q(1, l) > Z or l > a[-1] and hi > Y+Q(4, l)+root(Q(8, l)):
                break
            fs = a+(l,)
            if five and (not l % 25 or fs.count(5) > 2):
                continue
            fl = [w for w in fields(fs) if fs.count(5) < 2 or (5, 2, 5) in w]
            if not fl:
                continue
            if l > a[-1]:
                B = (b+(Q(j),) for t, b in pre for j in single(l) if t-Q(4+j, l) <= Y)
            else:
                B = static_data(fs)
            for b in B:
                if valid(fs, x-Q(1, l), b):
                    out.extend((fs, field, b) for field in fl)
    print("  length lists, records with fields and means", len({f for f, w, b in out}), len(out))
    return out


def run():
    print("Golden field, H at least 10^8, with and without five")
    for five in (True, False):
        coarse(five)


if __name__ == "__main__":
    run()
