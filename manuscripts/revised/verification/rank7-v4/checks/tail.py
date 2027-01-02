"""The unbounded last codegree with at most one four.

No cutoff is assumed for the last codegree or the unit index. The static
enumerator and the row generator are from the archived v3 calculation.
The product argument and the reduction to divisors are new.
"""
import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import ceil, gcd, isqrt, lcm, prod

from common import HERE, Q, dot
import q_five_frames as rows
from q_five_arithmetic import symbolic
from q_static import (K, bounds, mass, normclass, pf, square, trace, unit,
                      upper_root, v, window)

I = range(7)
width = Q(1, K)
qbounds = cache(bounds)


@cache
def signs(c, sp, fr):
    """Possible sums of second indicator evaluations by orbit."""
    fs = rows.tau(sp)
    s, h = rows.baseh(sp, fr)
    U = rows.uv(fr)
    E = rows.fixed_orientation(U,h)
    dual = rows.duals(sp,fr,U,h)
    if E is None or dual is None:
        return ()
    p = 1/(K*K*(s-width)-2/(s-width))
    kept = set()
    for z in rows.symbols(dual,fr,sp):
        if any(abs(h[i]) == 1 and dual[0][i] == i and z[i] != h[i] for i in E):
            continue
        b = rows.evalnz(sp,fr,z)
        if any(f%2 == 0 and a%2 for a,(f,r) in zip(b,sp)):
            continue
        q = 1 - sum(Q(a,f) for a,(f,r) in zip(b,sp))
        R = dot(z,z) - sum(Q(dot(x,z)**2,dot(x,x)) for block in fr for x in block)
        assert R >= 0 and q*q <= s*R
        lo, hi = qbounds(c,fs,s-width,s,p,dot(z,z))
        if (5,5) in sp and all(f == 5 or r != 5 for f,r in sp):
            lo = max(lo,2*(s-width)-Q(3,5))
        err = upper_root(R/K)
        bs = sum(Q(2*a*a,f*f*len(G)) for a,(f,r),G in zip(b,sp,fr))
        if max(lo,q-err) <= min(hi,q+err) and bs+max(0,abs(q)-err)**2 <= 1:
            kept.add(b)
    return tuple(sorted(kept))


def pair(rec, b):
    """A valuation-one line needs a totally ramified companion."""
    c,fs,fac,j,C,e,w = rec
    if c != 5 or any(g>1 and f%2 == 0 for g,d,f in fac):
        return True
    lines = [(z,f) for z,(g,d,f) in zip(b,fac) if f%4 == 2]
    if e == 1 and len(lines) == 1 and lines[0][1] <= 10:
        return False
    if e != 1 and len(lines) == 2:
        return sum(Q(z-1,f) for z,f in lines) == 0
    return True


@cache
def height(fr):
    """Bound T+2. Principal minors give the primitive squared covolume."""
    F = [x for group in fr for x in group]
    P = [[int(i==j)-sum(Q(x[i]*x[j],dot(x,x)) for x in F)
          for j in I] for i in I]
    def minor(i,j,h):
        a,b,c = P[i][i],P[j][j],P[h][h]
        u,v0,w = P[i][j],P[i][h],P[j][h]
        return a*b*c-a*w*w-b*v0*v0-c*u*u+2*u*v0*w
    minors = [minor(*J) for J in combinations(I,3)]
    N = lcm(*(x.denominator for x in minors))
    assert all(square(int(x*N)) for x in minors)
    assert all(N*x%1 == 0 for row in P for x in row)
    def C(i,j):
        m = N*(P[i][i]*P[j][j]-P[i][j]**2)
        assert m >= 0 and m%1 == 0
        return int(m)
    s = P[0][0]
    # A rational Perron coordinate would have absolute value 1 or 2.
    # Its static projection at the unit is then prescribed to within 4/K.
    p = [abs(x) for x in P[0]]
    candidates = [i for i in I if i and p[i]>Q(1,50) and C(i,0)
                  and all(p[i]==s*d or abs(p[i]-s*d)>Q(4,K) for d in (1,2))]
    cap = []
    for J in combinations(candidates,4):
        R = lcm(*(prod(C(i,j) for j in J if i!=j) for i in J))
        if not R:
            continue
        M = ceil(R**2*N**2*prod(s/(p[i]-Q(1,50)) for i in J))
        assert M*K >= 10**6*N
        cap.append(M*(s.denominator**2*(M+4))**2)
    assert cap
    return min(cap)


def proof_data(cover):
    """Verify every prime used for divisor enumeration by Lucas's criterion."""
    data = json.loads((HERE/'traces.json').read_text())
    primes = {2}
    for p,g,factors in data['proofs']:
        assert p>2 and all(q in primes for q in factors)
        assert prod(factors) == p-1 and pow(g,p-1,p) == 1
        assert all(gcd(pow(g,(p-1)//q,p)-1,p) == 1 for q in set(factors))
        primes.add(p)
    factors = {}
    for c,n,row in data['traces']:
        assert all(p in primes for p in row)
        assert prod(row)**2*(normclass(c) if n%2 else 1) == trace(unit(c),n)+2
        factors[c,n] = tuple(sorted(set(row)))
    assert set(factors) == cover
    return factors


@cache
def divisors(m, factors):
    ds = [1]
    for p in factors:
        part = ds[:]
        while m%p == 0:
            m //= p
            part = [p*a for a in part]
            ds.extend(part)
    assert m == 1
    return tuple(ds)


def search():
    stats = Counter()
    keep = defaultdict(set)
    seen = set()
    for rec in symbolic():
        stats['raw'] += 1
        c,fs,fac,j,C,e,w = rec
        assert c in (5,8)
        if fs == (4,7,7,7):
            rows.seven(rec,True)
            stats['sevens'] += 1
            continue
        if any(g > 2 for g,d,f in fac):
            assert fs == (5,7,7,7) and c == 5
            assert mass(fs)-upper_root(Q(7,K)) > window(c,fs)[1]
            stats['odd cubic'] += 1
            continue
        sp = rows.specof(fac)
        seen.add((c,sp))
        for fr in rows.frames(sp):
            if any(pair(rec,b) for b in signs(c,sp,fr)):
                keep[rec].add(fr)
    stats['initial frames'] = sum(len(rows.frames(sp)) for c,sp in seen)
    stats['records'] = len(keep)
    stats['frames'] = len({(r[0],r[2],fr) for r in keep for fr in keep[r]})
    stats['record-frame pairs'] = sum(map(len,keep.values()))
    queue = []
    max_n = Counter()
    for rec, frames in keep.items():
        c,fs,fac,j,C,e,w = rec
        s = mass(fs)
        a,b = s.as_integer_ratio()
        assert s-width > Q(1,6)
        assert normclass(c) != 1
        assert j or all(not square(2*a*b*C*B) for B in (1,normclass(c)))
        cap = max(map(height,frames))
        n = 2-j
        while True:
            T = trace(unit(c),n)
            if T+2>cap:
                break
            max_n[c] = max(max_n[c],n)
            if (T-2)%lcm(*fs,C)==0 and T+2 >= (K*s-1)**2:
                queue.append((rec,n))
            n += 2
    cover = {(r[0],n) for r,n in queue}
    print('Unbounded last codegree',dict(stats))
    print('Unit bounds',dict(max_n),'record/index pairs',len(queue),'traces',len(cover))
    return stats,max_n,queue,cover


def verify():
    stats,max_n,queue,cover = search()
    assert stats == {'raw':311,'sevens':7,'odd cubic':2,'initial frames':1472,
                     'records':45,'frames':60,'record-frame pairs':144}
    assert max_n == {5:218,8:86} and len(queue)==795 and len(cover)==47
    prime_data = proof_data(cover)
    tests = Counter()
    terminal=Counter()
    for rec,n in queue:
        c,fs,fac,j,C,e,w = rec
        a,b = mass(fs).as_integer_ratio()
        T = trace(unit(c),n)
        B = normclass(c) if n%2 else 1
        X = isqrt((T+2)//B)
        primes = tuple(sorted(set(pf(b)).union(prime_data[c,n])))
        for J in divisors(b*X,primes):
            tests['divisors'] += 1
            k,rem = divmod(b*(X+J),a*J)
            if rem or k<K or k%C or not square(k//C) or (T-2)%k:
                continue
            tests['codegrees'] += 1
            print('Last trial c, prefix, C, n, k, J, v5(k)',
                  c,fs,C,n,k,J,v(k,5))
            assert (c,fs,C,k)==(5,(4,5,8,20),10,9000)
            terminal[n]+=1
            if 5 in fs and v(k,5)>1:
                continue
            tests['survivors'] += 1
            raise AssertionError((rec,n,J,k))
    print('Last-codegree tests',dict(tests))
    assert terminal == {60:2,180:2}
    assert tests == {'divisors':625688,'codegrees':4}


if __name__ == '__main__':
    verify()
