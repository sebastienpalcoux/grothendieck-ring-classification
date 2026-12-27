"""Arithmetic shared by all one-moving-pair tests in rank seven.

Progressions refer to powers of the least totally positive unit.
Each triple (n, step, val) covers n + step*Z_{>=0} at fixed v2(N(D)).
A static orbit is recorded by (size, field discriminant, codegree),
using the conductor in place of the discriminant in degree three.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache, lru_cache
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from uniform_quadratic import (divisors, factors as factorization, fundamental,
                                square, squarefree_part as sf)

K = 3000


def upper_root(x):
    a, b = F(x).as_integer_ratio()
    return F(isqrt(a * 10**20 // b) + 1, 10**10)


def v(x, p):
    assert x
    i = 0
    while x % p == 0:
        x //= p
        i += 1
    return i


def pf(x):
    return tuple(p for p,a in factorization(x))


def symbol(d, p):
    if d % p == 0:
        return 0
    if p == 2:
        return 1 if d % 8 == 1 else -1
    return 1 if pow(d % p, (p-1)//2, p) == 1 else -1


@cache
def unit(c):
    """First solve the ordinary Pell equation. The unit index is 1 or 3."""
    assert fundamental(c)
    r = c if c % 2 else c//4
    z = a = isqrt(r)
    m, d, u, x, w, y = 0, 1, 1, a, 0, 1
    while x*x - r*y*y != 1:
        m = d*a - m
        d = (r-m*m)//d
        a = (z+m)//d
        u, x, w, y = x, a*x+u, y, a*y+w
    if c % 8 == 5:
        lo, hi = 2, 2*x
        while hi-lo > 1:
            t = (lo+hi)//2
            if t**3-3*t < 2*x:
                lo = t
            else:
                hi = t
        if hi**3-3*hi == 2*x and (hi*hi-4)%c == 0 and square((hi*hi-4)//c):
            return hi
    return 2*x


@cache
def normclass(c):
    t = unit(c)
    r = prod(p for p in pf(2*c) if v(t+2,p) % 2)
    assert (t+2)%r==0 and square((t+2)//r)
    return r


def mass(fs):
    L = lcm(*fs)
    return F(L - sum(L//f for f in fs), L)


def crt(r, m, b, n):
    g = gcd(m,n)
    if (r-b) % g:
        return
    return ((r + m*((b-r)//g * pow(m//g,-1,n//g) % (n//g))) % lcm(m,n),
            lcm(m,n))


def trace(T, n, m=0):
    x, y = 2, T
    for bit in bin(n)[2:]:
        if bit == '1':
            x, y = x*y-T, y*y-2
        else:
            x, y = x*x-2, x*y-T
        if m:
            x %= m
            y %= m
    return x


@lru_cache(maxsize=30000)
def period(T, p, e, plus=False):
    """Least positive n with T_n = 2 mod p^e, or the opposite coset."""
    assert p % 2 and e >= 1
    d = 1 if T % p == 2 else 2 if T % p == p-2 else p-symbol(T*T-4,p)
    for q in pf(d):
        while d % q == 0 and trace(T,d//q,p) == 2:
            d //= q
    while trace(T,d,p**e) != 2:
        d *= p
    if not plus:
        return 0, d
    if d % 2 == 0 and (trace(T,d//2,p**e)+2) % p**e == 0:
        return d//2, d


def heights(T, A, L, parity):
    """All eligible n from the two height divisibilities."""
    m = 3 if T % 2 else 1
    progress = crt(0,m,parity,2)
    for p, e in factorization(L):
        if p == 2:
            continue
        progress = crt(*progress, *period(T,p,e))
        if not progress:
            return
    for p,a in factorization(A):
        if p == 2:
            continue
        target = period(T,p,2*a,True)
        if not target:
            return
        progress = crt(*progress, *target)
        if not progress:
            return
    # An odd multiplier preserves both dyadic valuations.
    minus, plus = v(trace(T,m)-2,2), v(trace(T,m)+2,2)
    a, b = v(A,2), v(L,2)
    for j in range(3):
        r, modulus = 2**j, 2**(j+1)
        if j == 2:
            assert plus == 2
            r, modulus = 0, 4
            while minus < b:
                minus += 2
                modulus *= 2
        match = crt(*progress,r,modulus)
        if match and minus >= b and plus >= 2*a:
            yield match[0] or match[1], match[1], plus+2*(b-a)
        minus, plus = minus+plus, 2*v(trace(T,m*2**j),2)


def starts(c, fs, j):
    L = lcm(*fs)
    A = L-sum(L//f for f in fs)
    g = gcd(A,L)
    if A <= 0 or c*A*A > L*L+4*c or g & (g-1):
        return ()
    T = unit(c)
    return tuple((n,d,b) for n,d,b in heights(T,A,L,j)
                 if b >= v(c,2) and
                 (trace(T,min(n,200))-2)*(c*A*A-L*L) <= 4*L*L)


def inverse_bound(c, fs, first):
    s = mass(fs)
    return min(s/trace(unit(c),min(first,80)), F(2,lcm(*fs)**2)/s)


def bounds(c,fs,smin,smax,p,real=7):
    """Outer interval for Q. An empty interval is allowed."""
    f2 = sum(F(1,f*f) for f in fs)
    M = 2-2*smin*smin-4*f2
    if M<=0:
        return 1,-1
    lo = max(-3+4*smin+4*(1-smax)**2/M,
             3*(smin*smin+2*f2)-1-smax, 2*smin-1, F(1,7)-2*smax)
    h = upper_root(F(1,c))
    err = 2*upper_root(real*p)
    if c % 2==0:
        hi = 2*h-2*smin+4*p+err
        return max(lo,-hi),hi
    lo, hi = max(lo,-h-err), h+err
    b = 3*h-4*smin+8*p+err
    if c%8==5:
        hi = min(hi,b)
    else:
        lo = max(lo,-b)
    return lo,hi


def window(c,fs):
    s0 = mass(fs)
    s = s0-F(1,K)
    return bounds(c,fs,s,s0,1/(K*K*s-2/s))



@lru_cache(maxsize=3000)
def options(f,j):
    """All abelian orbits at a static codegree of multiplicity at most three."""
    line = (1,1,f)
    ans = [(line,)*j]
    if j>=2:
        for d in divisors(2*f):
            if d>f:
                continue
            if fundamental(d):
                ans.append(((2,d,f),)+(line,)*(j-2))
            if f%d==0 and fundamental(-d):
                ans.append(((2,-d,f),)+(line,)*(j-2))
    if j==3:
        cond = [p for p in pf(f) if p%3==1]
        if f%3==0:
            cond.append(9)
        for k in range(1,len(cond)+1):
            for t in combinations(cond,k):
                if f**3%(prod(t)**2)==0:
                    ans.append(((3,prod(t),f),))
    return tuple(ans)


def fields(fs):
    for groups in product(*(options(f,j) for f,j in Counter(fs).items())):
        fac = sum(groups,())
        neg = [(abs(d),f) for g,d,f in fac if g==2 and d<0]
        if len(neg)==1:
            d,f = neg[0]
            if f%d or not square(f//d):
                continue
        yield fac


def factors(fs,c):
    """Additional restrictions when five occurs."""
    if 5 in fs and (fs.count(5)>2 or any(f%25==0 for f in fs)):
        return
    for fac in fields(fs):
        if fac.count((1,1,5))>1 and symbol(c,5)!=1:
            continue
        yield fac


def square_class(c,fs,fac,j):
    return sf(c * prod(sf(f) for f in fs) *
              prod(sf(abs(d)) for g,d,f in fac if g==2) *
              (normclass(c) if j else 1))


def types(g,d,f,p):
    """One local factor = (mass, totally ramified, valuation-one line)."""
    line = F(1,f), True, v(f,p)==1
    if g==1:
        return [[line]]
    if g==2:
        if symbol(d,p)==1:
            return [[line]*2]
        return [[(F(2,f),d%p==0,False)]]
    if d%p==0:
        return [[(F(3,f),True,False)]]
    return [[line]*3,[(F(3,f),False,False)]]


def local_matching(c,fac,p,s):
    opts = [types(*t,p) for t in fac if t[-1]%p==0]
    if not any(u[2] for x in opts for L in x for u in L):
        return True
    for choice in product(*opts):
        lines = sum(choice,[])
        if symbol(c,p)==1:
            lines.extend([(None,True,False)]*2)
        else:
            lines.append((s,c%p==0,False))

        def match(rest):
            i = next((k for k in rest if lines[k][2]),None)
            if i is None:
                return True
            for j in rest-{i}:
                val,ram,_ = lines[j]
                if ram and (val is None or (val+lines[i][0]).denominator%p!=0):
                    if match(rest-{i,j}):
                        return True
            return False
        if match(set(range(len(lines)))):
            return True
    return False

