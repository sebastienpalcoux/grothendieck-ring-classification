"""Three simultaneous Pell equations at an involution.

Every comparison and every root test is an integer operation. The
deliberately widened intervals are only an acceleration. The exact
Fourier inequalities are checked again at each surviving integer.
"""

from math import gcd, isqrt
from functools import lru_cache


BITS = 16384
LIMIT = 1 << BITS
SCALE = 10**6


def sqfree(n):
    return all(n % (k*k) for k in range(2, isqrt(n)+1))


def disc(s):
    return s if s % 4 == 1 else 4*s


def slots(a, b):
    return (2*a, 2*b, a*b//gcd(a,b)**2)


def coeff(s, second=False):
    # B(d)^2 = coeff(s)/(4*d)
    if second:
        d = disc(s)
        return 8 if d % 2 else (16 if d % 8 == 0 else 32)
    return 9 if disc(s) % 2 else 16


def upper(s, second=False):
    return isqrt(SCALE**2 * coeff(s, second) // (4*disc(s))) + 1


def fundamental(s):
    # Successive convergents to sqrt(s), stopping at the first norm +1.
    r = isqrt(s)
    assert r*r < s
    m, d, a = 0, 1, r
    p0,p1,q0,q1 = 0,1,1,0
    while True:
        p0,p1 = p1,a*p1+p0
        q0,q1 = q1,a*q1+q0
        if p1*p1 - s*q1*q1 == 1:
            return p1 if p1 % 2 else 2*p1*p1-1
        m = d*a-m
        d = (s-m*m)//d
        a = (r+m)//d


@lru_cache(None)
def intervals(s, second=False):
    # Scaled closed intervals, super-sets of all possible lambda.
    r = fundamental(s)
    lo, hi = SCALE-upper(s,second), SCALE+upper(s,second)
    a, b = 1, r
    results = []
    while lo*b <= LIMIT*SCALE:
        results.append((lo*b, hi*b, b))
        a, b = b, 2*r*b-a
    return results


def intersections(params, second=False):
    seq = [intervals(s,second) for s in params]
    # For each interval in the first list, scan the contiguous runs
    # of intervals meeting it in the other two lists. Both endpoints
    # of each list increase. Neighbors in one list may overlap.
    pos = [0,0,0]
    for lo,hi,x in seq[0]:
        runs = []
        for i in (1,2):
            row = seq[i]
            while pos[i] < len(row) and row[pos[i]][1] < lo:
                pos[i] += 1
            end = pos[i]
            while end < len(row) and row[end][0] <= hi:
                end += 1
            runs.append(row[pos[i]:end])
        for b0,b1,y in runs[0]:
            for c0,c1,z in runs[1]:
                if max(b0,c0) <= min(b1,c1):
                    yield (x,y,z)


def candidates(params, ABC, second=False):
    a,b,c = ABC
    H = 1+a*b+a*c+b*c
    n = 2*(a*b*c+a+b+c)
    # lambda + 1/lambda = n/H, lambda > 1 integral.
    t, residue = divmod(n,H)
    if t <= 1 or t > LIMIT or t*residue != H or t % 2 == 0:
        return
    for x,s in zip(ABC,params):
        if 4*disc(s)*(x-t)**2 > coeff(s,second)*(x*x-1):
            return
    yield t


def run():
    fields, results, total = [], [], 0
    for a in range(1, 8, 2):
        for b in range(a+2, 64, 2):
            if not sqfree(b):
                continue
            params = slots(a, b)
            if sum(map(upper, params)) <= 984*SCALE//1000:
                continue
            fields.append((a,b))
            for abc in intersections(params):
                total += 1
                for lam in candidates(params, abc):
                    results.append((a,b,abc,lam))
    print(f"Pell: {len(fields)} fields, {total} interval triples through 2^{BITS}")
    print("Fields after the stronger 0.9995 bound:",
          [f for f in fields if sum(map(upper, slots(*f))) > 9995*SCALE//10000])
    for row in results:
        print("Pell survivor", row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
