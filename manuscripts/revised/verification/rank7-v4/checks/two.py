"""The two nonrational pairs. An exact replacement for the terminal search.

Only the first and tail bounds (small_H, large_H, tail_candidates) and
the prefix ending in coarse() are retained from q_two. No published
height list, surviving frames or fusion tensors are used to prune.
"""
from collections import Counter, defaultdict
from functools import cache
from math import gcd, isqrt, lcm, prod

from common import Q, cwr, dot, indicators, match, triples
import q_two as old
from q_five_frames import canonical, duals, extend, specof, uv
from uniform_quadratic import divisors, square

# Integral global dimensions through rank six. It is harmless to enlarge
# this set. It is used only for the disjoint-support exception.
LOWER = {1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 18, 20, 21, 24, 36, 60, 72, 168}


def mixed_heights(F, fs, m, k, e, M, s):
    """Trace congruences at the ACTUAL index. All indices in a proved interval."""
    T = F.T
    u, den = s.as_integer_ratio()
    assert s > 0 and not M % den
    A = u*M//den
    # Omitting the static discriminant enlarges the determinant bound.
    R = prod(fs)*k*k*F.B[m]//F.c
    assert R*F.c == prod(fs)*k*k*F.B[m]
    L = lcm(*fs, k*F.B[m])
    bound = gcd(L*L, R)
    if bound % den:
        return
    top = 2 + bound**5
    assert T[-1] > top
    b = Q(F.f[m], k)
    if den % b.denominator:
        return
    residue = (2-int(den*b)*pow(u,-1,den)) % den
    if (residue-T[m]) % b.denominator:
        return
    for n in range(m+1+(m%2 == e), len(T), 2):
        if T[n] > top:
            return
        if F.C[n] % A or (T[n]-residue) % den:
            continue
        if s*s*F.rho[n]+Q(F.C[m], k)**2*F.rho[m] > Q(1,F.c):
            return
        if fs[1] == 4 and T[1] % 2 and n % 3:
            continue
        if M % 2 == 0 and F.c == 5 and n % 3 and (k % 2 or not m % 3):
            continue
        if F.c == 5 and k % 2 == 0 and m % 3:
            if old.val(F.C[n])+old.val(M) != old.val(A)+old.val(k):
                continue
        yield n


def coordinates(B, s, t, T, positive=True):
    """Possible pairs (v_i, h_i) with Tr(d_i)=a. Avoid growing fractions."""
    ND = (T+2)/s**2
    assert not ND % 1 and not (s*ND) % 1
    N = 1/s
    w, d = t.as_integer_ratio()
    for v in range(isqrt(B)+1):
        gap = isqrt(int(4*d*d*(N-1)*(B-v*v)/B))
        for a in range(-((gap-v*w)//d), (v*w+gap)//d+1):
            h = Q(a*d-v*w, 2*d)
            norm = h*(a-h) - v*v*N/B
            if norm % 1 or norm == 0:
                continue
            if (a < 2 and norm > a-1) or (not v and (a % 2 or a < 2)):
                continue
            if positive and (ND % norm or (s*h*ND) % norm):
                continue
            C = B*h*h+N*v*v
            if C % 1 or (positive and (C*C) % norm):
                continue
            yield v, h


def assemble(C, B, s, L):
    """Join two ordered triples by their three Gram entries.

    Scale h by d to perform all pair tests and the dictionary join over Z.
    """
    d = lcm(*(h.denominator for v, h in C))
    w = d*d*(1/s-1)
    if w % 1:
        return
    x,y = s.as_integer_ratio()
    P = [(v, int(h*d)) for v, h in C
         if not (L*s*h) % 1 and not (L*(s*h*h+Q(v*v, B))) % 1]
    pair = [[not (h*u-g*v) % d and
             not L*(x*B*h*g+y*d*d*u*v) % (y*d*d*B)
             for u, g in P] for v, h in P]
    index = defaultdict(list)
    for i, j, k in cwr(range(len(P)), 3):
        if not (pair[i][j] and pair[i][k] and pair[j][k]):
            continue
        (v,h), (r,a), (b,c) = P[i], P[j], P[k]
        A, H, I = v*v+r*r+b*b, h*h+a*a+c*c, v*h+r*a+b*c
        if A > B or H > w or I*I > (w-H)*(B-A):
            continue
        index[A,H,I].append((i,j,k))
    for (A,H,I), first in index.items():
        rest = index.get((B-A, w-H, -I), ())
        for f in first:
            for r in rest:
                if f[-1] > r[0] or not all(pair[i][j] for i in f for j in r):
                    continue
                v = (0,) + tuple(P[i][0] for i in f+r)
                if gcd(*v) != 1:
                    continue
                h = (Q(1),) + tuple(Q(P[i][1], d) for i in f+r)
                assert dot(v,h) == 0 and dot(v,v) == B and s*dot(h,h) == 1
                yield h,v


def rows(F, fs, fac, m, k, s, nn, counts):
    L = lcm(*fs, k*F.B[m])
    A = prod(fs)*k*k*F.B[m]
    disc = old.disc(fac)*F.c
    assert not A % disc
    R = A//disc
    for delta in divisors(gcd(R, L*L)):
        if delta % s.denominator or not square(R//delta):
            continue
        B = int(s*delta)
        for n in nn:
            T = F.T[n]
            norm = (T+2)/(s*F.c*B)
            if not square((T-2)*delta) or norm % 1 or not square(int(norm)):
                continue
            t = Q(isqrt((T-2)*delta), B)
            counts['indices with B'] += 1
            C = list(coordinates(B, s, t, T))
            if not any(v*h for v,h in C):
                continue
            for h,v in assemble(C, B, s, L):
                if not any(x*y for x,y in zip(h,v)):
                    continue
                counts['mixed rows'] += 1
                yield n, t, h, v
        # Deliberately independent of nn, even when nn is empty.
        if 1/s not in LOWER or (1/s) % B:
            continue
        N = int(1/s)
        C = [(0,Q(i)) for i in range(1, isqrt(N-1)+1) if N % i == 0]
        C += [(j,Q(0)) for j in range(1, isqrt(B)+1)]
        for h,v in assemble(C,B,s,L):
            counts['disjoint rows'] += 1
            yield None, None, h, v


@cache
def partial(sp, h, v):
    """Complete the three static characters, preserving both given rows."""
    if not sp:
        return ((),)
    f,d = sp[-1]
    ans = []
    for fr in partial(sp[:-1], h, v):
        rows0 = (h,v) + tuple(r for R in fr for r in R)
        if not d:
            for x in extend(f, 1, rows0):
                ans.append(fr+((x,),))
            continue
        a = 2 if d % 4 == 1 else 1
        if (f*a*a) % (2*abs(d)):
            continue
        g = f*a*a//2
        seen = set()
        for y in extend(g//abs(d), 0, rows0):
            for x in extend(g, a, rows0+(y,), y if a == 2 else None):
                name = min(canonical(rows0+(x,y)),
                           canonical(rows0+(x,tuple(-t for t in y))))
                if name not in seen:
                    seen.add(name)
                    ans.append(fr+((x,y),))
    return tuple(ans)


def frames(F, sp, m, k, s, h, v, t, counts):
    z = Q(F.C[m], k)
    for fr in partial(sp,h,v):
        counts['partial'] += 1
        u, = uv(fr+((h,v),))
        M = dot(u,u)
        r = (F.T[m]-2)/(M*z)
        if not square(r.numerator*r.denominator):
            continue
        tt = Q(isqrt(r.numerator*r.denominator), r.denominator)
        a = tuple((Q(i==0)-s*h[i]-sum(Q(len(X)*X[0][i], f*X[0][0])
                   for (f,d),X in zip(sp,fr))) / z for i in range(7))
        assert z*dot(a,a) == 1 and dot(a,u) == 0
        du = duals(sp, fr, (v,u,a), h)
        if du is None or min(du[1]) < 0:
            continue
        for w in (tt,-tt):
            if any((2*x+w*y) % 1 or (x*x+x*w*y-y*y/(z*M)) % 1
                   for x,y in zip(a,u)):
                continue
            counts['static'] += 1
            other = (z,a,u,w)
            Z = triples(sp, fr, s, h, v, t, other)
            if Z is not None:
                counts['tensors'] += 1
                yield fr, du, other, Z


def modes(F, sp, fr, n, m, s, h, v, t, other, nu):
    """Bessel and the first column of the two compressed operators."""
    z, a, u, w = other
    q, b, B = s*dot(nu,h), dot(nu,v), dot(v,v)
    qh, bh, M = z*dot(nu,a), dot(nu,u), dot(u,u)
    if q*q+qh*qh+sum(Q(2*len(X)*dot(X[0], nu)**2, (f*X[0][0])**2)
                     for X,(f,d) in zip(fr,sp)) > 1:
        return False
    for x,y,C in old.modes(F.c):
        aux = F.rho[m]*(x*z+y*(qh-2*bh/(w*M)))**2
        if n is not None:
            perron = F.rho[n]*(x*s+y*(q-2*b/(t*B)))**2
        else:
            # Outward bounds from n >= m+1. No finite index cutoff.
            root = old.up(F.rho[m+1])-Q(1,old.SCALE)
            err = 2*old.up(s*b*b/(B*(F.T[m+1]+2)))
            perron = max(0, abs(x*s+y*q)*root-err)**2
        if F.c*(perron+aux) > C*C:
            return False
    return True


def terminal(F, fs, fac, m, k, s, n, t, h, v, counts):
    sp = specof(fac)    # Asserts that no cubic reaches this point.
    for fr,du,other,Z in frames(F,sp,m,k,s,h,v,t,counts):
        for nu in indicators(du,fr,sp,h,v,Z,family=n is None):
            counts['parities'] += 1
            if not modes(F,sp,fr,n,m,s,h,v,t,other,nu):
                continue
            counts['modes'] += 1
            if fs == (4,4,4):
                # Check the group table and its action for both the families
                # and the isolated heights without using any free coefficient.
                assert h[:4] == (1,1,1,1) and v[:4] == (0,0,0,0)
                for i in range(1,4):
                    for l in range(4,7):
                        assert Z[i,l,du[0][l]] == 1 and du[0][l] == l
                if any(i != du[0][i] for i in range(4)):
                    counts['cyclic'] += 1
                    continue
                # The common supports give the Klein four calculation.
                assert all(r[4:] == (0,0,0) for X in fr for r in X)
                q, z = s*dot(nu,h), other[0]
                lower = max(4*s, 3*(4*s*s+2*z*z+Q(1,4))-2*s)
                assert 2*q < lower
                counts['Klein'] += 1
                continue
            if (F.c, fs) == (5, (4,5,5)):
                assert sp[0] == (4,0) and dot(fr[0][0],nu) != 0
                counts['four with two fives'] += 1
                continue
            assert n is not None
            p = match('HeckeDual',Z,du[0])
            print('HeckeDual, permutation to the catalogue', p)
            print('h*9', tuple(int(9*r) for r in h), 'v', v, 'nu', nu)
            yield F.c, fs, m, k, n, s*t


def old_bounds():
    fields = tuple(old.conductors())
    assert [F.c for F in fields] == [5,8,12,13,17,21,24,28,29,33]
    small = [(n,k,fs) for F in fields for n,k,fs,_ in old.small_H(F)]
    assert small == [(2,30,(5,10,10)),(2,50,(5,5,25)),(4,30,(5,30,30))]
    upper = {(c,fs,b) for c,fs,fac,b in old.large_H()}
    assert upper == {(5,(4,5,20),(2,1,8)),
                     (8,(4,6,12),(2,0,6)), (8,(4,6,12),(2,2,2)),
                     (8,(4,6,12),(2,2,4))}
    assert Q(19,10) > 3*old.up(Q(2,5))+Q(16,10**7)+2*old.up(Q(14,10**7))
    tail = set()
    for F,(f,g),fac,b,m,k,A,d in old.tail_candidates():
        assert f == 4 and len(fac) == 2
        if (g,m,k) == (5,3,8):
            assert (b,A,d) == ((2,1),4,0)
        if g % 4 == 0:
            assert b == (2,g//2-2)
        tail.add((F.c,g,b,m,k,A,d))
    assert len(tail) == 20
    assert {(c,g,m,k) for c,g,b,m,k,A,d in tail} == (
        {(5,g,1,3) for g in (5,6,7,8,9,10,12,14,16,18,20)}
        | {(5,5,3,k) for k in (6,7,8)}
        | {(5,6,3,k) for k in (6,7)} | {(8,6,1,6)})
    print('Initial bounds checked for small H, large H and large h')
    return fields


def verify():
    counts = Counter()
    results = []
    for F in old_bounds():
        for fs,fac,b in old.statics(F):
            if F.c == 8 and fs in ((4,8,8),(5,5,10)):
                continue
            if not old.static_options(F.c,fs,fac):
                continue
            for m,k,e,M,s in old.coarse(F,fs,fac,b):
                counts['prefix'] += 1
                nn = list(mixed_heights(F,fs,m,k,e,M,s))
                counts['mixed indices'] += len(nn)
                if nn:
                    counts['max n'] = max(counts['max n'], max(nn))
                if not nn and 1/s not in LOWER:
                    continue
                counts['union'] += 1
                for n,t,h,v in rows(F,fs,fac,m,k,s,nn,counts):
                    results.extend(terminal(F,fs,fac,m,k,s,n,t,h,v,counts))
    print('Two moving pairs', dict(counts))
    print('Survivors', results)
    assert results == [(5,(4,5,20),2,15,6,Q(4,3))]
    assert counts == {"prefix":76214,"mixed indices":500,"union":406,"max n":84,
                      "indices with B":1316,"mixed rows":674,"disjoint rows":71,
                      "partial":297,"static":369,"tensors":54,"parities":294,
                      "modes":56,"Klein":12,"cyclic":41,"four with two fives":2}
    return counts


if __name__ == '__main__':
    verify()
