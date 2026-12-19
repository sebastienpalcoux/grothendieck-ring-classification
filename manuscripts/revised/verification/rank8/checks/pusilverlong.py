"""Four static codegrees at discriminant eight. Bound the largest."""
from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations_with_replacement as reps
from math import isqrt, lcm, prod

from puhigh import up
from pumidmove import powers
from pumidproduct import ceiling_root, coordinates, divisors, excess
from puquadratic import sf
from pustatic import extend, frame, orbits, pair, primes, usable
from signedfour import data
from threefixed import dot, partitions, single, static_data, v2

K = 21000
N = 10**6


def even_index(p):
    # The first power equal to a scalar in F_p must be -1 at even index.
    x, y = 1, 0
    for i in range(1, p+2):
        x, y = (3*x+4*y) % p, (2*x+3*y) % p
        if not y:
            return x == p-1 and i % 2 == 0
    raise AssertionError(p)


def at_five():
    L = []
    for b in (4, 6, 7, 8):
        for g in range(max(b, 6), 430):
            if g % 5 == 0:
                continue
            w = (Q(4, 5)-Q(1, b)-Q(1, g))/2
            if w*w+(w-Q(1, 20))**2 > Q(12503, 100000) or w.denominator % 2:
                continue
            if not all(even_index(p) for p in primes(w.numerator) if p != 2):
                continue
            for r in orbits((b, g), 8):
                c = sf(b*g*prod(abs(d) for i, d in r))
                if c % 5 not in (1, 4):
                    continue
                l = 5*c*(1 if c % 5 == 4 else 4)
                if w*w+(w-Q(1, l))**2 <= Q(12503, 100000):
                    L.append((b, g, l, w))
    print("  necessary pairs at five, least companion and mass", L)


def heads():
    for v in reps(range(4, 15), 2):
        if 5 in v or v[1] == 4:
            continue
        for y in range(v[1], 500):
            if y == 5:
                continue
            f = v+(y,)
            if f.count(6) >= 2 and f != (6, 6, 12):
                continue
            x = 1-sum(Q(1, j) for j in f)
            if x > Q(598, 1000):
                break
            yield f, x


def evaluations(f):
    for b in static_data(f):
        z = tuple(a/g for a, g in zip(b, f))
        if 2*dot(z, z) <= 1 and dot(z, b) <= 8:
            yield b, 1-sum(z), 1-2*dot(z, z), 8-dot(z, b)


def two_mass(f, x, w, h):
    s = x-w
    v = Q(1, 2)-s
    e = Q(1, K)
    assert v > Q(145, 1000)
    if any(v < Q(1, 8)+Q(1, 8*j) <= v+e for j in range(1, 8)):
        return "rational"
    if any(v < Q(1, 4)-Q(1, g) <= v+e for g in f if g % 4 == 0):
        return "static"
    if Q(1, 4)-2*e <= v < Q(1, 4):
        return "static"
    d = (s-e)**2+w*w-Q(4, h)-4*e**2
    if d+v*v/2 > Q(1, 8):
        return
    if d+v*v <= Q(1, 8)+4*(v.denominator*e)**2:
        return "irrational"


def params(x):
    for m, T, A, J, B, C in powers(8):
        if T > N+1 or (m > 1 and x > Q(516, 1000)):
            break
        step = 2 if m % 2 else 4
        top = min(C//(x-Q(1, K)-Q(353555, 10**6)), N*C//T)
        for a in range(step, top+1, step):
            w = Q(C, a)
            if w >= Q(1, 2):
                continue
            if w*w*Q(T-2, T+2)+(x-Q(1, K)-w)**2 <= Q(1, 8)+Q(4, K*K):
                yield m, a, w, B*a*a, Q(a*T, C)


@cache
def values(m, a):
    A, B, h, w, e = data(m, a, 2)
    out = []
    for i in range(-2*isqrt(4*A), 2*isqrt(4*A)+1, 2):
        d = isqrt(2*h//A)+2
        p = B*i//A
        for j in range(p-d+((p-d-A//4) % 2), p+d+1, 2):
            Y, E = 2*(A*i-2*B*j), 2*(B*i-A*j)
            cost = i*Y-2*j*E
            if cost > 8*h or abs(Y) > h or 2*(4*B+abs(E)) > h:
                continue
            u, v = Q(Y, h), Q(E, h)
            if h % 16 == 8 and u != w:
                continue
            out.append((i, j, u, Q(cost, h), 2*(2*e+v)**2, 2*(2*e-v)**2))
    return out


def coarse():
    large, two, other = set(), [], []
    k = Q(1, K)
    for f, x in heads():
        pars = list(params(x))
        if f[0] == 4:
            for m, a, w, h, Y in pars:
                name = two_mass(f, x, w, h)
                if name:
                    two.append((f, m, a, name, x-w))
        for b, q, bb, S in evaluations(f):
            if 2*x+abs(q) <= Q(1029, 1000):
                large.add((f, tuple(map(int, b))))
                assert all(g.denominator == 1 for g in b)
            if f[0] == 4 and b[0]:
                continue
            err = up(S*k)
            for m, a, w, h, Y in pars:
                if 2*(x-k)+abs(q) > 1+up(S*(k+4/Y))+4/Y+Q(1, 1000):
                    continue
                s = x-w
                p = 2*k*k/(s-k)
                E = 2*k+4*p+up(S*(k+4*p))
                for i, j, u, cost, z, v in values(m, a):
                    y = max(abs(q-u)-err, 0)
                    if cost+y*y/s > S or u*u+y*y > bb:
                        continue
                    if z+max(abs(2*s+q-u)-E, 0)**2 > Q(1, 2):
                        continue
                    if v+max(abs(2*s-q+u)-E, 0)**2 > Q(1, 2):
                        continue
                    other.append((f, b, m, a, i, j))
    print("  both pairs large", sorted(large))
    print("  positive evaluation at four", two)
    print("  remaining records before blocks", len(other))
    return other


def pieces(f, b):
    for w in orbits(f, 8):
        F = tuple(int(d == 1) for g, d in w for _ in range(1+(d != 1)))
        E = [single(g) if d else (t,) for g, t, d in zip(f, b, F)]
        for B in product(*E):
            if sum(Q(a*a, g) for a, g in zip(B, f)) > 8:
                continue
            if any(sum(i-j for i, j, h in zip(B, b, f) if g == h) for g in f):
                continue
            if all(F) and any(g == h and i > j for g, h, i, j in zip(f, f[1:], B, B[1:])):
                continue
            assert all(Q(i).denominator == 1 for i in B)
            yield w, F, tuple(map(int, B))


def inert(w, c, p):
    """Pair all rational-residue local factors of valuation one at p."""
    T = []
    for g, d in w:
        if g % p or g % (p*p) == 0:
            continue
        u = pow(g//p, -1, p)
        if d == 1:
            T.append(u)
        elif d % p == 0:
            T.append(2*u)
        elif pow(d, (p-1)//2, p) == 1:
            T.extend([u, u])

    def match(T):
        if not T:
            return True
        return any((t+T[0]) % p == 0 and match(T[1:j]+T[j+1:])
                   for j, t in enumerate(T) if j)
    if match(T):
        return True
    return c % p == 0 and any(match(T+[c//p*i*i]) for i in range(1, p))


def parts(f, b, w, F, m, a, i, j):
    A, L, h, y, _ = data(m, a, 2)
    q = Q(2*(A*i-2*L*j), h)
    W = 2*v2(a)+(m % 2)
    shifts = (q-y,)+tuple(Q(z-1, g) for z, g in zip(b, f))
    disc = prod(abs(g) for r, g in w)
    l = sf(prod(f)*disc*2**(m % 2))
    r = F.index(0) if 0 in F else -1
    assert not any(d != 1 and g % 2 == 0 and d % 8 == 1 for g, d in w)
    top = max([v2(a)]+list(map(v2, f)))
    for t in partitions(6, -1):
        D, H, R, _, _, Z = t
        if W == 3 and t.count(H) > 1:
            continue
        z = t[2:-1]
        if r >= 0 and (z[r] != z[r+1] or f[r] == 8 and z[r] == R and f[0] == 4):
            continue
        if any(g % 2 and t.count(p) != 2-d for g, d, p in zip(f, F, z)):
            continue
        if any(g % 2 == 0 and t.count(p) < 2 for g, p in zip(f, z)):
            continue
        if any((f[d]+f[e]-2*(b[d]-b[e])) % 8 for d in range(3) for e in range(d)
               if F[d]*F[e] and z[d] == z[e]):
            continue
        if any(t.count(p) != 2+(r >= 0 and z[r] == p)
               for g, d, p in zip(f, F, z) if d and v2(g) == 1):
            continue
        if any(p == H and W != 4 for g, d, p in zip(f, F, z) if d and v2(g) == 1):
            continue
        if any(abs(sum(a0 for a0, p in zip(shifts, t[1:]) if p == e))
               > (Q(1, K)+up(Q(8, K)) if Z == e else 0) for e in set(t) if e != D):
            continue
        for n in (0, 1):
            c = sf(l*2**n)
            if any(not inert(w, c, p) for p in (3, 5)):
                continue
            for k in range(v2(c), top+3, 2):  # k here denotes the valuation
                if k == 0 and t.count(Z) != 1 or k > 0 and t.count(Z) == 1:
                    continue
                if k == 1 and (t.count(Z) != 2+(r >= 0 and z[r] == Z)
                               or Z == H and W != 4):
                    continue
                if any((sum(v2(g) for g, p in zip(f, z) if p == e)
                        -v2(disc)*(r >= 0 and e == z[r])+(W-3)*(e == H)
                        +(n-3)*(e == D)+k*(e == Z)) % 2 for e in set(t)):
                    continue
                if any(v2(sum((Q(1, g) for g, p in zip(f, z) if p == e),
                              y if H == e else Q(0)).denominator) != (k if e == Z else 0)
                       for e in set(t) if e != D):
                    continue
                if any((v2(g) == 1 and k != 1 or v2(g) > 1 and k < 2)
                       and p == Z for g, p, d in zip(f, z, F) if d):
                    continue
                u = v2((1-y-sum(Q(1, g) for g in f)).denominator)
                for e in (range(1, k+1) if u == k and k >= 1 else [1+max(u, k)]):
                    V = 2*e+n
                    if V < max(3, W, 2*top, 2*k):
                        continue
                    if k == 1 and Z == D and V != 4:
                        continue
                    if any(p == D and v2(g) == 1 and V != 4 for g, d, p in zip(f, F, z) if d):
                        continue
                    yield t, c, 1+n


def residues(G, t, w):
    # H = 2a + a sqrt(2), with character (b+h)+b sqrt(2)
    keys = [tuple((x+y) % 2 for x, y in zip(*G[3:]))]
    part = [t[1]]
    j = 0
    for f, d in w:
        if d == 1:
            keys.append(tuple(x % 2 for x in G[j]))
        elif d % 2 == 0:
            keys.append(tuple((x+d//4*y) % 2 for x, y in zip(G[j], G[j+1])))
        elif d % 8 == 5:
            if any(y % 2 for y in G[j+1]):
                keys.append(None)
            else:
                keys.append(tuple((x-y)//2 % 2 for x, y in zip(G[j], G[j+1])))
        else:
            assert f % 2
            keys.append("odd")
        part.append(t[2+j])
        j += 1+(d != 1)
    return all((part[x] == part[y]) == (a == b)
               for x, a in enumerate(keys) for y, b in enumerate(keys[:x]))


@cache
def forms(w, a):
    out = []
    for F in frame(w):
        if not usable(F):
            continue
        for b in extend(F, 0, a//2):
            for h in extend(F+(b,), 1, a//2):
                G = F+(b, h)
                if not usable(G):
                    continue
                r = tuple(x+y for x, y in zip(b, h))
                rows, S = [], []
                j = 0
                for f, d in w:
                    if d == 1:
                        rows.append(F[j])
                    else:
                        if d < 0:
                            S = [i for i, u in enumerate(F[j+1]) if u]
                        rows.extend([tuple(Q(x, 2 if d % 4 else 1) for x in F[j])]*2)
                    j += 1+(d != 1)
                if S and len(S) != 2:
                    continue
                allowed = set()
                for e in product(*((0,) if k in S else (-1, 1) for k in range(1, 8))):
                    nu = (1,)+e
                    allowed.add((tuple(pair(nu, z) for z in rows), pair(nu, r), pair(nu, b)))
                out.append((G, allowed))
    return out


def planes(records):
    count = 0
    L = set()
    for f, means, m, a, i, j in records:
        for w, F, b in pieces(f, means):
            for t, c, B in parts(f, b, w, F, m, a, i, j):
                count += 1
                assert m == 1
                for G, Z in forms(w, a):
                    if (b, i, j) in Z and residues(G, t, w):
                        x = 1-sum(Q(1, g) for g in f)-Q(2, a)
                        L.add((x, a, c, B, G))
    print("  block records, frames", count, len({r[-1] for r in L}))
    return L


@cache
def bound(F):
    V, P, I = coordinates(F)
    x = P[0][0]
    H = [y/x for y in P[0]]
    G = [[x*P[i][j]-P[0][i]*P[0][j] for j in range(8)] for i in range(8)]
    D = excess(V, I)
    r = len(I)
    assert r >= 4 and x > Q(1, 5)
    assert all(Q(1, 44) < abs(H[i]) <= Q(8, 5) and G[i][i] > 0 and
               K*G[i][i]/x < (Q(3, 5)*H[i]*(x*K-1))**2 for i in I)
    kb = tb = 0
    for i in I:
        m, factor = 0, Q(D*D)
        for j in I:
            A = G[i][i]*G[j][j]-G[i][j]**2
            d = lcm(*(v.denominator for v in (G[j][j], x, 2*P[0][j], P[j][j])))
            assert d <= 2100 and A >= 0
            if A:
                u = Q(1, 5)*A/G[i][i]
                m += 1
            else:
                u = Q(1, d)
            factor *= Q(7, abs(H[j]))*Q(10**7, isqrt(u*10**14//1))
        assert r+m > 4 or x == Q(23, 84)
        if x == Q(23, 84):
            k = ceiling_root((factor*x.denominator**(r-2))**2, 2*r+m-6)
        else:
            k = ceiling_root(factor**2, r+m-4)
        t = ceiling_root(factor**2*k**(r-m)*x**(2*r-4), r-2)
        kb, tb = max(kb, k), max(tb, t)
    return kb, tb


def units(L):
    trials = 0
    for x, a, c, B in sorted({v[:-1] for v in L}):
        Y = lcm(a, x.denominator)
        assert (x == Q(23, 84)) == (a == 8)
        if a == 8:
            assert c == 42 and B == 1
        for n, T, A, J, r, C in powers(8):
            if T >= 10**(49 if a == 8 else 31):
                break
            if r != B or n == 1:
                continue
            if a == 8:
                d = powers(8)[n//2-1]
                assert n % 2 == 0 and J == d[3]*d[-1]
                td = sorted(set(q*y for q in divisors(Y*d[3], 10**9)
                                for y in divisors(d[-1], 10**9) if q*y < 10**9))
            else:
                td = divisors(Y*J, 10**8)
            for t in td:
                k = c*t*t
                if k < K or Y*(T-2) % k:
                    continue
                trials += 1
                s = x*k-1
                if C % s:
                    continue
                h = int(C/s)
                assert h*k % a or (x*(T-2)-Q(T-2, k)+Q(8, a)).denominator != 1
    print("  trials, compatible scales", trials, 0)


def run():
    print("Four static codegrees at discriminant eight, last at least", K)
    at_five()
    L = planes(coarse())
    for j in (False, True):
        rows = {G for x, a, c, B, G in L if (a == 8) == j}
        k, t = map(max, zip(*(bound(G) for G in rows)))
        print("  frames, bounds for k and T", len(rows), k, t)
        assert k < 10**(18 if j else 16) and t < 10**(49 if j else 31)
    units(L)


if __name__ == "__main__":
    run()
