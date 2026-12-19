"""Four equal negative codegrees. Interval tests use only integer arithmetic."""

from functools import lru_cache
from itertools import product
from math import gcd, isqrt
from pell import fundamental, sqfree

SCALE = 10**6
HEIGHT = 10**10


def upper(d):
    # Strict upper bound on SCALE * 2/sqrt(d).
    return isqrt(4*SCALE*SCALE//d) + 1


def fields():
    ds = [i for i in range(5, 1701, 4) if sqfree(i)]
    for i in ds:
        if 3*upper(i) < 994000:
            break
        for j in ds:
            if j <= i:
                continue
            if upper(i) + 2*upper(j) < 994000:
                break
            k = i*j//gcd(i,j)**2
            if j < k and upper(i)+upper(j)+upper(k) >= 994000:
                yield i,j,k


@lru_cache(None)
def intervals(d):
    t = upper(d)
    e = fundamental(d)
    a,b = 1,e
    result = []
    while b*(SCALE-t) <= HEIGHT*SCALE:
        result.append((b, b*(SCALE-t), b*(SCALE+t)))
        a,b = b,2*e*b-a
    return result


def small(ds):
    for (a,x,h),(b,y,i),(c,z,j) in product(*map(intervals,ds)):
        if max(x,y,z) > min(h,i,j) or len({a%8,b%8,c%8}) != 1:
            continue
        L = 1 + a*b + a*c + b*c
        N = 2*(a*b*c + a+b+c)
        t,r = divmod(N,L)
        assert t <= 1 or t*r != L
        yield a,b,c


def bound(ds,types,k):
    # Upper bound for 6*SCALE times the sum of support functions.
    s = 0
    for d,t in zip(ds,types):
        f = 1 if d%8 == 1 else -1
        if t == "1":
            m = 3*abs(2+k*f)
        elif t == "0":
            m = abs(2+k*f) + 2*abs(k*f-1)
        else:
            m = 3*abs(k)
        s += m*upper(d)
    return s


@lru_cache(None)
def data(d):
    a = fundamental(d)
    c = isqrt((a*a-1)//d)
    assert a*a-d*c*c == 1 and c%4 == 0 and a%8 in (1,7)
    return a%8, c%8 == 4


def signs(ds,types):
    # Every A has the same residue. Only odd powers have h=2.
    for e in (1,7):
        if all((t != "1" and (e == 1 or data(d)[0] == e))
               or (t == "1" and data(d) == (e,True))
               for d,t in zip(ds,types)):
            return True
    return False


def run():
    triples = list(fields())
    count = sum(1 for ds in triples for _ in small(ds))
    print("four fours: conductor triples, small intervals",len(triples),count)
    survivors = []
    for ds in triples:
        for ts in product("01X",repeat=3):
            if ts.count("X") > 1:
                continue
            if any(bound(ds,ts,k) < 6*999000 for k in range(-2,3)):
                continue
            if signs(ds,ts):
                survivors.append((ds,"".join(ts)))
    print("four fours: possible modes",survivors)
    assert survivors == [((5,13,65),"010"), ((5,13,65),"01X"),
                         ((5,17,85),"001"), ((5,29,145),"010")]
    for ds,ts in survivors:
        i = next(j for j,d in enumerate(ds) if d%8 == 1)
        assert ts[i] in "0X" and not data(ds[i])[1]


if __name__ == "__main__":
    run()
