"""Four rational codegrees for Q(sqrt(2)). Finite spectra and products."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import isqrt, lcm, prod

from pufinite import sizes
from puhigh import up
from pumidrows import small_orbits
from puquadratic import info, positions, sf, trseq
from pustatic import extend, pair
from signedfour import codegree

N = 10**8
P = [(n, t, *info(t, 8)) for n, t in trseq(8, 10**196)]


@cache
def possible(g, r):
    return small_orbits(g, r) if r > 1 else [(1,)]


def fields(f, classes):
    for z in product(*(possible(g, f.count(g)) for g in sorted(set(f)))):
        w = tuple((g, d) for g, H in zip(sorted(set(f)), z) for d in H)
        if sf(prod(g//-d for g, d in w if d < 0)) != 1:
            continue
        if sf(prod(f)*prod(abs(d) for g, d in w)) in classes:
            yield w


def lengths(a=(), x=Q(1), u=Q(5, 8)):
    if len(a) == 3:
        h = a[-1]
        cap = min(20999, 1//(x-u)) if x > u else 20999

        def last():
            if cap >= h:
                yield h
            if len(set(a)) == 3:
                for d in (sf(prod(a)), sf(2*prod(a))):
                    for j in range(isqrt(h//d)+1, isqrt(cap//d)+1):
                        yield d*j*j
            else:
                yield from range(h+1, cap+1)

        for k in last():
            f = a+(k,)
            if f.count(6) >= 2 and (f[:2] != (6, 6) or f[2] < 12):
                continue
            if f.count(6) == 1 and sum(i % 3 == 0 for i in f) < 2:
                continue
            if len(set(f)) in (1, 4) or any(fields(f, (1, 2))):
                yield f, x-Q(1, k)
        return
    for f in range(a[-1] if a else 4, 700):
        if x-Q(4-len(a), f) > u:
            break
        if f == 5 or a and f == 4:
            continue
        if f == 6 and a.count(6) and (a.count(6) >= 2 or 4 in a):
            continue
        yield from lengths(a+(f,), x-Q(1, f), u)


def scales(x):
    g, b = x.numerator, x.denominator
    for m, t, _, _, B, C in P:
        if t > N+1:
            return
        h = P[m][1]
        if 8*g*g*(h-2)*(t-2) > b*b*((h+2)*(t-2)+(h-2)*(t+2)):
            return
        limit = min(N*C//t, 1000*C)
        u = up(Q(h+2, 8*(h-2)))
        if x > u:
            limit = min(limit, C//(x-u))
        step = 4//B
        for a in range(step*(1+(C*b//g)//step), limit+1, step):
            if (8*((a*g-C*b)**2*(h-2)*(t+2)+(C*b)**2*(t-2)*(h+2))
                    <= (a*b)**2*(h+2)*(t+2)):
                yield m, t, B, C, a


def spectra(f, x, v):
    m, t, b, M, a = v
    L = lcm(*f, a)
    W = L//a*M
    U = L//x.denominator*x.numerator-W
    if U % 4 == 0:
        return
    bound = (U*U*L**4+2*L*L)**2+2
    assert bound < 10**196
    for n, T, A, J, B, C in P[m:]:
        if T > bound:
            return
        if C % U or L*U % A:
            continue
        k = C//U*L
        if k*k*B % 8 or (B == 1 and k//a % b):
            continue
        if 8*(U*U*(T-2)*(t+2)+W*W*(t-2)*(T+2)) > L*L*(T+2)*(t+2):
            continue
        if any((U*(T**j-2**j)+W*(t**j-2**j)) % L for j in range(1, 5)):
            continue
        yield n, T, L, U, A


def axes(d):
    return ((1,)+tuple(i[2]//2 for i in d), (0,)+tuple(i[3] for i in d))


@cache
def extensions(G, e, f):
    return tuple(extend(G, e, f))


def frames(G, w):
    if not w:
        yield G
        return
    f, g = w[0]
    if g == 1:
        for z in extensions(G, 1, f):
            yield from frames(G+(z,), w[1:])
    else:
        l = 2 if g % 2 else 1
        for t in extensions(G, 0, 2*f//abs(g)):
            for a in extensions(G+(t,), l, f*l*l//2):
                if l == 2 and any((x-y) % 2 for x, y in zip(a, t)):
                    continue
                yield from frames(G+(a, t), w[1:])


def last_pair(d, r, G, m, a):
    n, T, L, U, Y = r
    A, B = codegree(m, a, 2)
    h = A*A-2*B*B
    w = Q(2*A, h)
    V = (U,)+tuple(x[1] for x in d)

    def p(i, j):
        if not i or not j:
            z = Q(V[i+j], L)
        else:
            z = Q(V[i]*V[j]+Y*d[i-1][0]*d[j-1][0], L*U)
        return int(i == j)-z-sum(Q(x[i]*x[j], pair(x, x)) for x in G[2:])
    R = [p(0, j) for j in range(8)]
    assert R[0] == w
    b = []
    for j in range(8):
        u = (w*p(j, j)-R[j]*R[j])*h/8
        if u.denominator != 1 or u < 0 or isqrt(u.numerator)**2 != u:
            return
        b.append(isqrt(u.numerator))
    i = next(j for j in range(1, 8) if b[j])
    for j, z in enumerate(b):
        v = (w*p(i, j)-R[i]*R[j])*h/8
        assert abs(v) == b[i]*z
        if v < 0:
            b[j] = -z
    for o in (-1, 1):
        c = tuple(o*z for z in b)
        t = tuple((p*h+4*B*x)/(2*A) for p, x in zip(R, c))
        if any(v.denominator != 1 for v in t):
            continue
        t = tuple(map(int, t))
        assert pair(t, t)*2 == A and pair(c, c)*4 == A and 2*pair(t, c) == B
        assert all(not pair(z, t) and not pair(z, c) for z in G)
        yield t, c


def coefficients(record):
    f, v, r, d, w, F, t, c = record
    m, _, _, _, a = v
    n, T, L, U, Y = r
    R = codegree(n, L*P[n-1][-1]//U, 2)
    H = codegree(m, a, 2)

    def real(g, y, h, i, j, k):
        x = g[i]*g[j]+2*y[i]*y[j]
        z = g[i]*y[j]+g[j]*y[i]
        l = x*g[k]+2*z*y[k]
        p = z*g[k]+x*y[k]
        A, B = h
        return Q(2*(l*A-2*p*B), A*A-2*B*B)
    for i, j, k in product(range(8), repeat=3):
        z = real(*F[:2], R, i, j, k)+real(t, c, H, i, j, k)
        p = 2
        for g, h in w:
            y = F[p]
            x = y[i]*y[j]*y[k]
            if h == 1:
                z += Q(x, g)
            else:
                b = F[p+1]
                v0 = b[i]*b[j]*y[k]+(1 if h > 0 else -1)*(y[i]*b[j]+b[i]*y[j])*b[k]
                z += Q(2*(x+(h if h % 2 else h//4)*v0), g*(8 if h % 2 else 1))
            p += 1+(h != 1)
        yield z


def full(rows):
    count = Counter()
    finals = []
    for f, x, v, r, z in rows:
        m, _, _, _, a = v
        n = r[0]
        if f == (7,)*4:
            L, U = r[2:4]
            k = L*P[n-1][-1]//U
            assert a % 7 and k % 7 == 0 and k % 49
            X, Y = codegree(n, k, 2)
            assert (X % 49, Y % 49) == (21, 0)
        for w in fields(f, (1+((m+n) % 2),)):
            count[0] += len(z)
            for d in z:
                for F in frames(axes(d), w):
                    count[1] += 1
                    for t, c in last_pair(d, r, F, m, a):
                        record = f, v, r, d, w, F, t, c
                        count[f] += 1
                        C = tuple(coefficients(record))
                        if all(h.denominator == 1 and h >= 0 for h in C):
                            finals.append((record, tuple(map(int, C))))
    print("  field choices and static frames", count[0], count[1])
    print("  full frames", sorted((f, count[f]) for f in count if isinstance(f, tuple)))
    return finals


@cache
def dimensions(r):
    n, T, L, U, A = r
    return sizes(L, U, A, tuple(positions(8, T, L, U, A)))


def search():
    rows = []
    num = scales0 = spectra0 = dim0 = 0
    for f, x in lengths():
        num += 1
        for v in scales(x):
            scales0 += 1
            for r in spectra(f, x, v):
                spectra0 += 1
                if f == (4, 7, 7, 7) and v[1]*v[-1] > 4000*v[-2]:
                    continue
                dim0 += 1
                z = dimensions(r)
                if z:
                    rows.append((f, x, v, r, z))
    print("  lengths, scales, spectra, dimension tests", num, scales0, spectra0, dim0)
    print("  spectra with dimensions, lists", len(rows), sum(len(a[-1]) for a in rows))
    return full(rows)


def indicators(r, C):
    f, v, rr, d, w, F, t, c = r
    G = F[2:]
    star = [next(j for j in range(8) if C[64*i+8*j]) for i in range(8)]
    for e in product(*((0,) if i != star[i] else (-1, 1) for i in range(1, 8))):
        nu = (1,)+e
        B = []
        for g in G:
            k = pair(g, nu)
            if g[0] == 2 and k != 2 or g[0] == 0 and k != 0:
                break
            if g[0] == 1 and pair(g, g) == 4 and k not in (0, 2):
                break
            B.append(k if g[0] == 1 else 1)
        else:
            x, y = pair(F[0], nu), pair(F[1], nu)
            i, j = pair(t, nu), pair(c, nu)
            q, u = Q(10*x-14*y, 56), Q(2*i-2*j, 8)
            e0, v0 = Q(7*x-10*y, 56), Q(i-2*j, 8)
            assert q+u+sum(Q(b, g) for b, g in zip(B, f)) == 1
            if q*q+u*u+2*sum(Q(b, g)**2 for b, g in zip(B, f)) > 1:
                continue
            if any(2*((Q(1, 4)+k*e0)**2+(Q(1, 4)+k*v0)**2) > Q(1, 2)
                   for k in (-1, 1)):
                continue
            skew = [(i, j) for i in range(8) if nu[i] < 0 for j in range(8)
                    if C[64*j+8*star[j]+i] % 2]
            yield nu, tuple(B), (x, y), (i, j), skew


def run():
    L = search()
    assert len(L) == 7
    for (r, C) in L:
        assert r[1] == (1, 6, 2, 2, 8)
        assert r[2] == (3, 198, 56, 10, 1)
        assert all(h == -7 if g == 7 else h == 1 for g, h in r[4])
    unique = {C: r for r, C in reversed(L)}
    assert len(unique) == 5
    result = []
    for C, r in sorted(unique.items(), key=lambda z: (z[1][0], z[1][5][:2], z[1][6])):
        tr = tuple(sum(C[i*64+9*j] for j in range(8)) for i in range(8))
        print("  S", len(result)+1, "maximum, traces", max(C), tr)
        print("    rows", r[5]+r[6:])
        good = []
        for nu, b, D, H, skew in indicators(r, C):
            print("    signs", nu, b, D, H, "odd at", skew[:1])
            if not skew:
                good.append(nu)
        assert tuple(coefficients(silver_record(len(result)+1))) == C
        result.append(len(good))
    assert result == [1, 0, 1, 1, 1]





def silver_record(i):
    """The rows displayed in the text. Initial entries are supplied here."""
    if i == 1:
        F = ((1,2,3,5,7,8,8,8), (0,1,1,4,5,5,6,6),
             (1,0,-1,-1,1,0,0,0), (2,-2,0,0,-2,0,1,1),
             (0,0,0,0,0,0,-1,1), (1,-2,-1,3,1,2,-2,-2))
        t, c = (1,0,1,1,1,-2,0,0), (0,-1,1,0,1,-1,0,0)
    elif i in (2, 3):
        F = ((1,4,4,4,5,6,7,11), (0,2,2,3,3,5,5,8),
             (1,0,0,0,-1,0,-1,1), (2,-1,-1,-2,0,0,2,0),
             (0,1,-1,0,0,0,0,0), (1,-2,-2,2,3,-2,-1,1))
        if i == 2:
            t, c = (1,0,0,0,1,2,-1,-1), (0,0,0,-1,1,1,-1,0)
        else:
            t, c = (1,0,0,2,-1,0,1,-1), (0,0,0,1,-1,-1,1,0)
    else:
        assert i in (4, 5)
        F = ((1,3,5,5,5,5,7,11), (0,1,3,3,4,4,5,8),
             (2,0,-1,-1,0,0,-2,2), (0,0,1,-1,0,0,0,0),
             (2,-2,0,0,-1,-1,2,0), (0,0,0,0,1,-1,0,0))
        if i == 4:
            t, c = (1,-1,1,1,1,1,-1,-1), (0,-1,1,1,0,0,-1,0)
        else:
            t, c = (1,1,-1,-1,1,1,1,-1), (0,1,-1,-1,0,0,1,0)
    f = (4,7,7,28) if i < 4 else (7,)*4
    w = ((4,1),(7,-7),(28,1)) if i < 4 else ((7,-7),)*2
    return f, (1,6,2,2,8), (3,198,56,10,1), (), w, F, t, c


if __name__ == "__main__":
    run()
