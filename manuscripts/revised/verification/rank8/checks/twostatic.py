"""Static shared codegrees. Exact character table completion.

For extra data x and a vacuum list, see tworanges. In the final
stage V is a list of (f,discriminant,trace,difference coefficient),
using the row itself and an empty difference for rational rows.
All pairings have weights (2,2,1,1,1,1).
"""
from fractions import Fraction as Q
from functools import cache, lru_cache
from math import gcd, isqrt, lcm, prod
from collections import Counter, defaultdict
from itertools import product, combinations_with_replacement, permutations
from integral import divisors
from twoforms import sf, ord2
from twoextra import square, modes
from tworanges import records, FT, idx, common


# Decompose the rational mass in sorted order.
@cache
def stf(c, G, a):
    ds = tuple((f for f in divisors(G * 2) if f > 4 or (f == 3 and c % 3 != 2)))
    out = []

    def rec(y, n, start, v):
        if n == 1:
            if y.numerator == 1 and y.denominator >= start and (y.denominator in ds):
                out.append(v + (y.denominator,))
            return
        for f in ds:
            if y * f > n:
                break
            if f >= start and y * f > 1:
                rec(y - Q(1, f), n - 1, f, v + (f,))
    rec(a, 4, 3, ())
    return out


# Trace recurrence, stopping permissively if the period is long.
@cache
def small(c, N, s, g, l):
    K = lcm(g, l)
    A = s * K
    if A % 1:
        return False
    a = int(A)
    if gcd(a, l) not in (1, 2, 4) or (l % 8 == 0 and gcd(a, l) > 2):
        return False
    t, B = FT[c]
    mod = lcm(l, N * a * a)
    y, z = (2, t % mod)
    i = 0
    while True:
        i += 1
        if N == (B if i % 2 else 1) and (z - 2) % l == 0 and ((z + 2) % (N * a * a) == 0):
            return True
        y, z = (z, (t * z - y) % mod)
        if y == 2 and z == t % mod and (i % 2 == 0):
            return False
        if i > 200000:
            return True

def allowed(x, t, f):
    c, N, B, h, H, j, k, r, e, s, q, D, w, R = x
    G, g, l = common(x)
    L = lcm(l, *f)
    for i, K, P in t:
        if not i:
            if small(c, N, s, g, L):
                yield (i, K, P)
        else:
            T = idx(c)[i - 1][1]
            if (T - 2) % L or K % L:
                continue
            yield (i, K, P)


# Over-approximate the possible evaluation orbits: singletons and pairs.
def moments(f, c, v, w):
    if len(f) == 0:
        return v == 0 and w == 0
    x = f[0]
    if w < 0 or v * v > w * sum((Q(1, a) for a in f)):
        return False
    t = isqrt(int(w * x))
    for j in (1,) if x % 2 else range(-t + t % 2, t + 1, 2):
        if moments(f[1:], c, v - Q(j, x), w - Q(j * j, x)):
            return True
    if len(f) == 1 or f[1] != x:
        return False
    for loss in (0, 2):
        if w < loss:
            continue
        h = (w - loss) * x
        t = isqrt(int(h / 2))
        for j in (1,) if x % 2 else range(-t, t + 1):
            a = h - 2 * j * j
            if a < 0:
                continue
            for b in range(1 if x % 2 else isqrt(int(2 * a / c)) + 1):
                if c * b % 2:
                    continue
                if moments(f[2:], c, v - Q(2 * j, x), (a - Q(c * b * b, 2)) / x):
                    return True
    return False

@cache
def data():
    r = defaultdict(list)
    for x, t in records():
        c, M, B, h, H, j, k, r0, e, s, q, D, w, R = x
        G, g, l = common(x)
        for f in stf(c, G, Q(1, 2) - s):
            if max(Counter(f).values()) < 2 and sf(c * M * prod(f)) != 1:
                continue
            rows = tuple(allowed(x, t, f))
            if not rows or not moments(f, c, 1 - q, R):
                continue
            r[f].append((x, rows))
    return r


# Signed quadratic discriminants which pass the length conditions.
@cache
def quadr(f):
    out = [1]
    for e in divisors(2 * f):
        if e > f or e == 1:
            continue
        for d in (e, -e):
            y = d // 4 if d % 4 == 0 and d // 4 % 4 in [2, 3] else d if d % 4 == 1 else 0
            if not y or sf(abs(y)) != abs(y):
                continue
            if d < 0 and f % e:
                continue
            out.append(d)
    return tuple(out)

def splits(f):
    if not f:
        yield ()
        return
    x = f[0]
    for w in splits(f[1:]):
        yield (((x, 1),) + w)
    if len(f) > 1 and f[1] == x:
        for w in splits(f[2:]):
            for e in quadr(x)[1:]:
                if w and w[0][0] == x and (w[0][1] == 1):
                    continue
                if w and w[0][0] == x and (w[0][1] < e):
                    continue
                yield (((x, e),) + w)


# Apply the determinant and a one-dimensional antisymmetric test.
def patterns(f, c, N):
    for v in splits(f):
        if sf(prod((abs(y) for x, y in v)) * c * N * prod(f)) != 1:
            continue
        neg = [abs(y) for x, y in v if y < 0]
        if len(neg) == 1 and (not all((square(Q(x, -y)) for x, y in v if y < 0))):
            continue
        yield v
P = (2, 2, 1, 1, 1, 1)

def dot(x, y):
    return 2 * x[0] * y[0] + 2 * x[1] * y[1] + x[2] * y[2] + x[3] * y[3] + x[4] * y[4] + x[5] * y[5]


# Integral elimination. Free columns parametrize the nullspace,
# up to a single common denominator d. Column zero remains free.
@lru_cache(100000)
def null(R):
    V = [[x * a for x, a in zip(row, P)] for row in R]
    pp = []
    for i in range(1, 6):
        k = len(pp)
        r = next((l for l in range(k, len(V)) if V[l][i]), None)
        if r is None:
            continue
        V[r], V[k] = (V[k], V[r])
        for l in range(len(V)):
            if k == l or not V[l][i]:
                continue
            v = [z * V[k][i] - V[l][i] * y for z, y in zip(V[l], V[k])]
            t = gcd(*v)
            if not t:
                return
            V[l] = [h // t for h in v]
        pp.append(i)
    if len(pp) < len(R):
        return
    d = lcm(*(V[k][i] for k, i in enumerate(pp)))
    F = []
    for j in range(6):
        if j in pp:
            continue
        x = [0] * 6
        x[j] = d
        for k, i in enumerate(pp):
            x[i] = -d * V[k][j] // V[k][i]
        F.append((P[j], tuple(x)))
    return (d, tuple(F))


# Fix the first coordinate. Range over the free coordinates other
# than the last, then solve one quadratic exactly. Sort the four columns.
@lru_cache(20000)
def sphere(R, f, c):
    n = null(R)
    if not n or f < 2 * c * c:
        return ()
    d, M = n
    if len(M) == 1:
        if all((c * x % d == 0 for x in M[0][1])):
            u = tuple((x * c // d for x in M[0][1]))
            return (u,) if dot(u, u) == f else ()
        return ()
    w = M[-1][1]
    A = dot(w, w)
    out = []

    def rec(j, v, N):
        if j == len(M) - 1:
            b = dot(v, w)
            D = b * b + A * (f * d * d - dot(v, v))
            if D < 0 or isqrt(D) ** 2 != D:
                return
            for r in sorted({-b + isqrt(D), -b - isqrt(D)}):
                if r % A:
                    continue
                u = tuple((x + r // A * y for x, y in zip(v, w)))
                if any((x % d for x in u)):
                    continue
                t = tuple((x // d for x in u))
                cols = tuple(zip(*R, t))[2:]
                if cols != tuple(sorted(cols)):
                    continue
                out.append(t)
            return
        a, u = M[j]
        k = isqrt(N // a)
        for i in range(-k, k + 1):
            rec(j + 1, tuple((x + i * y for x, y in zip(v, u))), N - i * i * a)
    rec(1, tuple((c * x for x in M[0][1])), f - 2 * c * c)
    return tuple(out)


# A rational or trace row is orthogonal to the positive dimension.
# For a rational shared row use the difference-module parity test.
def proper(row, f):
    if min(row) >= 0:
        return False
    if sum((bool(x) for x in row[1:])) == 1:
        if row[0] % min(row) or (row[1] and abs(row[1]) >= row[0]):
            return False
    if row[0] == 1:
        g = sum((x % 2 for x in row[2:]))
        if g and (not any((b % 2 and f // b % 4 == g % 4 and (f // b >= g) for b in divisors(f)))):
            return False
    return True


# The two parts of a quadratic pair are its trace and its difference
# divided by the square root of the signed discriminant.
def frames(B):
    V = []
    for i, (f, d) in enumerate(B):
        if d == 1:
            V.append((f, 1, i))
        else:
            V.extend(((2 * f, 2, i), (2 * f // abs(d), 0, i)))
    V = sorted(V)

    def rec(R, Y):
        if len(R) == 4:
            h = null(R)
            if h is None:
                return
            d, M = h
            w = M[-1][1]
            if min(w) < 0:
                return
            s = gcd(*w)
            v = tuple((y // s for y in w))
            yield (v, tuple(((f, d, Y[i, 1] if d == 1 else Y[i, 2], () if d == 1 else Y[i, 0]) for i, (f, d) in enumerate(B))))
            return
        n, r, i = V[len(R)]
        f, e = B[i]
        for row in sphere(R, n, r):
            if r and (not proper(row, f)):
                continue
            if not r and e < 0 and (row[1] or sum(row)):
                continue
            if (i, 2 - r) in Y:
                a, b = (row, Y[i, 0]) if r else (Y[i, 2], row)
                if any(((x - e * y) % 2 for x, y in zip(a, b))):
                    continue
            if r == 1 and i > 0 and (B[i] == B[i - 1]) and (row < Y[i - 1, 1]):
                continue
            yield from rec(R + (row,), {**Y, (i, r): row})
    yield from rec((), {})

def duals(V):
    A = tuple(zip(*(r for f, d, a, b in V for r in ([a] if d == 1 else [a, b]))))
    z = tuple((z for f, d, a, b in V for z in ([1] if d == 1 else [1, 1 if d > 0 else -1])))
    for p in permutations((2, 3, 4, 5)):
        Q0 = (0, 1, *p)
        if any((Q0[j] != i for i, j in enumerate(Q0))):
            continue
        if sum((i != j for i, j in enumerate(Q0))) != 2 * sum((d < 0 for f, d, a, b in V)):
            continue
        if all((A[j] == tuple((x * y for x, y in zip(A[i], z))) for i, j in enumerate(Q0))):
            yield Q0


# The dimension plane uses H and a primitive normal v. N=v.v, d=Delta.
def firstv(f, V, v, s):
    N = dot(v, v)
    L = lcm(4, *f)
    d = N / s
    if d % 1 or L * L % d or 16 * prod(f) % d:
        return
    H = (Q(1),) + tuple((-sum((Q(a[i], g) for g, e, a, b in V)) / s for i in range(1, 6)))
    if any((y == 0 and (x <= 1 or x % 1 or (i > 1 and x % 2)) for i, (x, y) in enumerate(zip(H, v)) if i)):
        return
    if any(((s * H[i] * H[j] + Q(v[i] * v[j], N)) * L % 1 for i in range(6) for j in range(i, 6))):
        return
    return (H, N, int(d))

def prelim():
    for f, S in sorted(data().items()):
        s = S[0][0][9]
        Z = defaultdict(list)
        for x, t in S:
            for v in patterns(f, *x[:2]):
                Z[v].append((x, t))
        for B, BT in Z.items():
            for v, V in frames(B):
                F = firstv(f, V, v, s)
                if not F:
                    continue
                H, N, d = F
                c, M = BT[0][0][:2]
                if sf(d) != sf(c * M):
                    continue
                for dual in duals(V):
                    yield (f, V, v, dual, H, N, d, BT)

def merge(r, m, t, n):
    d = gcd(m, n)
    if (r - t) % d:
        return
    k = n // d
    return (r + (t - r) // d * pow(m // d, -1, k) % k * m, m * k)


# Pairs (x,y) represent the affine expression x+y*j.
# Combine all constraints on the height j by the generalized CRT.
def products(V, s, v, H, N):
    vals = {}
    r, m = (0, 1)
    for t in combinations_with_replacement(range(1, 6), 3):
        stat = 0
        for f, d, a, b in V:
            y = prod((a[i] for i in t))
            if d != 1:
                y = Q(y + d * sum((a[t[i]] * b[t[i - 1]] * b[t[i - 2]] for i in range(3))), 4)
            stat += Q(y, f)
        x = stat + s * prod((H[i] for i in t)) + sum((H[t[i]] * v[t[i - 2]] * v[t[i - 1]] for i in range(3))) / N
        y = prod((v[i] for i in t)) / (s * N)
        if y == 0 and x < 0 or y.denominator % x.denominator:
            return
        l = y.denominator
        g = -int(x * l) * pow(y.numerator, -1, l) % l
        z = merge(r, m, g, l)
        if not z:
            return
        r, m = z
        vals[t] = (x, y)
    return (r, m, vals)

def indicators(V, f, dual, H, s, v, d, q, w, N0):
    for t in product([1], (1, -1) if N0 == 4 else [0], *([1, -1] if i == dual[i] else [0] for i in range(2, 6))):
        if dot(H, t) * s != q or dot(v, t) ** 2 != d * w:
            continue
        for g, a, b, r in V:
            if g % 2 and (dot(b, t) != b[0] or (r and dot(r, t))):
                break
        else:
            yield t


# An object of indicator -1 has even multiplicity in simple ends.
def force(t, dual, F, j):
    for m, z in enumerate(t):
        if z >= 0:
            continue
        for i in range(1, 6):
            a, b = F[tuple(sorted((m, i, dual[i])))]
            if (a + b * j) % 2:
                return
    return True


# At finite index, match the actual height and use dimension divisibility.
# For n>32 retain both parity choices, without any upper bound on j.
def checks(x, ts, t, v, H, N, d, j, m, F):
    c, M, B, h, h2, u, u2, u3, e, s, q, D, w, R = x
    r = dot(v, t)
    for i, k, P0 in ts:
        if i == 0:
            yield (i, k)
            continue
        T = idx(c)[i - 1][1]
        a = isqrt((T - 2) // d)
        if a * a * d != T - 2 or (a - j) % m:
            continue
        if min((b + g * a for b, g in F.values())) < 0:
            continue
        rho = Q(T - 2, T + 2)
        if any((c * (rho * (z * s + q - Q(2 * r, a * d)) ** 2 + (0 if e else u3[i0])) > p * p for i0, (z, p) in enumerate(modes(c)))):
            continue
        tr = [2 * y + a * b / s for b, y in zip(v, H)]
        nm = [y * y + y * b * a / s - b * b / (s * N) for b, y in zip(v, H)]
        if any((tr[z] % 2 or nm[z] % 4 or tr[z] < 0 for z in range(2, 6))):
            continue
        if tr[1] % 2 or (nm[1] - 1) % 2 or tr[1] < 0:
            continue
        if any((t0 == 0 or k * k * M % t0 for t0 in nm)):
            continue
        yield (i, k)

def main():
    z1 = z2 = z3 = z4 = z5 = 0
    for f, V, v, dual, H, N, d, BT in prelim():
        z1 += 1
        s = Q(N, d)
        P = products(V, s, v, H, N)
        if not P:
            continue
        z2 += 1
        b, g, F = P
        for x, ts in BT:
            c, M, B, h, h2, u, u2, u3, e, s, q, D, w, R = x
            for t in indicators(V, f, dual, H, s, v, d, q, w, B):
                z3 += 1
                for j in (b, b + g):
                    if not force(t, dual, F, j):
                        continue
                    z4 += 1
                    ind = list(checks(x, ts, t, v, H, N, d, j, 2 * g, F))
                    if ind:
                        z5 += 1
                        yield (f, V, v, dual, H, N, d, x, t, ind, j, 2 * g)
    print('stats', z1, z2, z3, z4, z5)


def run():
    lists = data()
    print("Rational quadruples",len(lists),"with extra data",sum(map(len,lists.values())))
    triples = {x for f in lists for x,n in Counter(f).items() if n>=3}
    quartets = {(f[0],x[0],x[1]) for f,z in lists.items()
                for x,t in z if len(set(f))==1}
    print("Repeated at least three times",sorted(triples),"quartets",sorted(quartets))
    assert triples=={8,10,12,16,20} and quartets=={(12,12,1)}
    examples = set()
    for f,V,v,dual,H,N,d,x,t,ind,j,m in main():
        c,M,B,h,h2,u,u2,u3,e,s,q,D,w,R=x
        for i,k in ind:
            examples.add((c,B,h,h2,u,u2,f,i))
            if c==5 and B==6:
                assert h==8 and e and any(a==8 and disc==1 for a,disc,_,_ in V)
            elif c==5:
                assert H[1]==Q(1,9) and v[1]==1 and d==80 and N==9
                assert (h,h2,u,u2)==(16,20,6,4)
                if i:
                    assert (i,k)==(6,160) and dot(H,t)*2+dot(v,t)*2/s==132
            else:
                assert c==8 and (i,k,d)==(2,32,32)
                if e:
                    continue
                assert (h,h2)==(2,32) and dual[2]==5
                assert v==(0,1,1,1,1,1) and tuple(3*y for y in H)==(3,1,-2,4,-2,-2)
                def triple(i,j,k):
                    a,b=products(V,s,v,H,N)[2][tuple(sorted((i,j,k)))]
                    return a+b
                assert [triple(2,2,l) for l in range(1,6)]==[0,1,2,0,1]
                assert [triple(2,5,l) for l in range(1,6)]==[1,1,0,0,1]
    for row in sorted(examples):
        print("Static remainder",row)


if __name__=="__main__":
    run()
