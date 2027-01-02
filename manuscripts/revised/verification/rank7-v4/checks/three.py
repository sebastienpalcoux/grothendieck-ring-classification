"""One rational codegree in rank seven. Section 'One rational codegree'.

No assumption of positive descent in the off-Perron branch. The case
with disjoint supports is proved analytically in the paper.
"""
from collections import Counter
from itertools import count
from math import gcd, isqrt, lcm, prod

from common import Q, dot, cwr, plane
from two import coordinates, assemble, partial, divisors, square
from q_one import (G, det_ok, divides, mul, num, phi, powers, preliminary,
                   profiles, smaller, trace)
from q_five_frames import directions


def degree(c, j, k):
    # N(G)/k, an integer multiple of G in O_K.
    if c == 8:
        assert j == 1 and k % 2 == 0
        return 2*k
    return k*(5 if j % 2 else 1)


def bounds(c, f, j, k, i, h):
    g1, g2 = degree(c,j,k), degree(c,i,h)
    L = lcm(f,g1,g2)
    R, rem = divmod(f*g1*k*g2*h,c*c)
    assert not rem
    return L, R, gcd(R, L*L)


def five(stats):
    """Use only the published small-pair bounds and power sums."""
    preliminary()
    for f, j, k, i, h, L, M, R in profiles():
        stats['profiles'] += 1
        s = Q(M,L)
        _, _, U = bounds(5,f,j,k,i,h)
        top = 2+U**5
        for n in count(1):
            T = trace(phi(2*n))
            if T > top:
                break
            v = num(n)
            if v % M and M % v:
                continue
            d, rem = divmod(v*L,M)
            if rem or (n % 2 == 0 and d % 5) or not smaller(G(i,h),G(n,d)):
                continue
            if (j,k) != (i,h) and not det_ok(f,n,j,i):
                continue
            if (T+2)*(5*M*M-R) > 20*M*M:
                continue
            pairs = ((n,d),(j,k),(i,h))
            if not powers(j,k,i,h,L,M,T):
                continue
            for p, b in pairs:
                if b % f or not all(divides(p,b,z,w) for z,w in pairs):
                    continue
                pu = (p,b) == (n,d)
                assert not (v % M if pu else M % v)
                # Off the Perron pair also check indices beyond 'top' below.
                yield (5,f,j,k,i,h,n,s,T), pu
        # Independently guard the alternative cut-off when E != D.
        assert T+2 > 5*M*M


def eight():
    f = 4
    for a,b in ((6,6),(6,8),(6,10),(6,12),(8,8)):
        s = Q(3,4)-Q(2,a)-Q(2,b)
        _, _, U = bounds(8,f,1,a,1,b)
        top = 2+U**5
        T0,T1 = 2,6
        for n in count(1):
            T = T1
            T0,T1 = T1,6*T1-T0
            if T > top:
                break
            if not n % 2 and a != b:
                continue
            if Q(T-2,T+2)*s*s+Q(2,a*a)+Q(2,b*b)>Q(1,8):
                continue
            B = 1 if n % 2 == 0 else 2
            z = isqrt((T+2)//B)
            assert z*z*B == T+2
            if (z/s) % lcm(4,(2//B)*a,(2//B)*b):
                continue
            yield (8,f,1,a,1,b,n,s,T), True


def mixed(spec, pu, stats):
    c,f,j,k,i,h,n,s,T = spec
    L,R,U = bounds(c,f,j,k,i,h)
    for delta in divisors(U):
        if delta % s.denominator:
            continue
        if not square(R//delta) and ((j,k)!=(i,h) or not square(c*(R//delta))):
            continue
        B = int(s*delta)
        norm = (T+2)/(s*c*B)
        if not square((T-2)*delta) or norm % 1 or not square(int(norm)):
            continue
        stats['delta'] += 1
        t = Q(isqrt((T-2)*delta),B)
        C = list(coordinates(B,s,t,T,positive=pu))
        if not any(v*a for v,a in C):
            continue
        for a,v in assemble(C,B,s,L):
            if any(x*y for x,y in zip(a,v)):
                yield a,v,t


def gram(c,j,k,m):
    """Gram entries of p,y with aggregate row p+omega*y."""
    if c == 8:
        return m*k,m*k//2,m*k//2
    g = G(j,k)
    q = Q(m*trace(mul(g,phi(-2))),5)
    r = Q(m*trace(g),5)
    w = Q(m*trace(mul(g,phi(-1))),5)
    assert not any(z % 1 for z in (q,r,w))
    return int(q),int(r),int(w)


def first(c,j,k,m,a,v,x):
    q,r,w = gram(c,j,k,m)
    for y in directions(r,0,(a,v,x)):
        row = (Q(-w,m),) + y[1:]
        for p in directions(q,m,(a,v,x,row)):
            assert dot(p,y) == w
            yield p,y


def second(data,P):
    """The residual projection has rank two and nonzero unit column."""
    spec,a,v,t,x = data
    c,f,j,k,i,h,n,s,T = spec
    p,y = P
    q,r,w = gram(c,j,k,1)
    L, B = q*r-w*w, dot(v,v)

    def projection(u,l):
        Z = r*p[u]*p[l]+q*y[u]*y[l]-w*(p[u]*y[l]+y[u]*p[l])
        return (int(u==l)-s*a[u]*a[l]-Q(v[u]*v[l],B)
                -Q(x[u]*x[l],f)-Q(Z,L))

    M = [[projection(u,l) for u in range(7)] for l in range(7)]
    q,r,w = gram(c,i,h,1)
    assert M[0][0] == Q(r,q*r-w*w)
    b = next(u for u in range(1,7) if M[u][u]*M[0][0] != M[0][u]**2)
    Y = [M[u][b]*M[0][0]-M[0][u]*M[0][b] for u in range(7)]
    z = Q(r,dot(Y,Y))
    if not square(z.numerator*z.denominator):
        return
    for sign in (1,-1):
        scale = Q(isqrt(z.numerator*z.denominator),z.denominator)*sign
        Y1 = tuple(scale*d for d in Y)
        if any(d % 1 for d in Y1):
            continue
        X1 = tuple(d/M[0][0]+Q(w*v0,r) for d,v0 in zip(M[0],Y1))
        if any(d % 1 for d in X1):
            continue
        assert dot(X1,X1)==q and dot(X1,Y1)==w and dot(Y1,Y1)==r
        yield tuple(map(int,X1)),tuple(map(int,Y1))


def params(c,P,m):
    # The two-row formula for the row (p+omega*y)/m, with
    # reciprocal lengths m/G and m/G', also for aggregate entries.
    p,y = P
    q,r,w = dot(p,p),dot(y,y),dot(p,y)
    s = Q(r*m*m,q*r-w*w)
    a = tuple(Q(u,m)-Q(z*w,r*m) for u,z in zip(p,y))
    t = Q(int(c==5),m)+Q(2*w,r*m)
    return s,a,y,t


def tensor(data,P,H=None,fixed=()):
    spec,a,v,t,x = data
    c,f,j,k,i,h,n,s,T = spec
    args = [params(c,P,1),params(c,H,1)] if H else [params(c,P,2)]
    for tri in cwr(range(1,7),3):
        if not H and sum(l in fixed for l in tri) < 2:
            continue
        val = plane(s,a,v,t,*tri)+Q(prod(x[l] for l in tri),f)
        val += sum(plane(*z,*tri) for z in args)
        if val % 1 or val < 0:
            return tri,val
    return None


def repeated(data,P,stats):
    spec,a,v,t,x = data
    c,f,j,k,i,h,n,s,T = spec
    p,y = P
    lines = [l for l in range(7) if not v[l] and a[l] == 1]
    assert len(lines) <= 4
    if any(y[l] for l in lines):
        stats['invertibles'] += 1
        return
    u,b,y0,t0 = params(c,P,2)
    B,r = dot(v,v),dot(y0,y0)
    fixed = [l for l in range(7) if
             s*a[l]**2+Q(v[l]**2,B)+Q(x[l]**2,f)+u*b[l]**2+Q(y0[l]**2,r)==1]
    assert fixed == [0,5,6]
    obstruction = tensor(data,P,fixed=fixed)
    assert obstruction is not None and obstruction[1] % 1
    stats['fractional'] += 1
    print('  repeated',spec[:7],'at',obstruction)


def run(spec,pu,stats):
    c,f,j,k,i,h,n,s,T = spec
    m = 1 + int((j,k)==(i,h))
    stats['spectra'] += 1
    stats['max n'] = max(n,stats['max n'])
    for a,v,t in mixed(spec,pu,stats):
        stats['rows'] += 1
        for fr in partial(((f,0),),a,v):
            x = fr[0][0]
            stats['rational'] += 1
            data = spec,a,v,t,x
            for P in first(c,j,k,m,a,v,x):
                if m == 2:
                    stats['repeated'] += 1
                    repeated(data,P,stats)
                else:
                    stats['first'] += 1
                    for H in second(data,P):
                        stats['both'] += 1
                        assert tensor(data,P,H) is not None


def main():
    stats, other, c8 = Counter(),Counter(),Counter()
    for spec,pu in five(stats):
        run(spec,pu,stats if pu else other)
    for spec,pu in eight():
        run(spec,pu,c8)
    print('5, Perron',stats)
    print('5, other',other)
    print('8',c8)
    assert stats['profiles']==18384 and stats['max n']==63
    assert stats['repeated']==15 and stats['invertibles']==12
    assert other['spectra']==7 and c8['spectra']==19
    print('All overlapping configurations excluded.')


if __name__ == '__main__':
    main()
