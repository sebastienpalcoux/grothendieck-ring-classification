"""A symbolic sixth length in the golden field. The suffix k is at least
10^6 throughout. The first five lengths are bounded by goldenprefix.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import isqrt, lcm, prod

from goldenprefix import extra, near_five
from pumidsymbol import fields
from pumidrows import small_orbits
from puquadratic import sf
from pustatic import primes, valuation

K = 10**6


@cache
def allocate(other, n):
    """Give each rational six its own possible dyadic partner."""
    if not n:
        return True
    for f in sorted(set(other)):
        if f % 2:
            continue
        for i in ([1] if f % 4 == 2 else range(2, other.count(f)+1)):
            if f >= 320*i or (f % 3 and f >= 40*i):
                continue
            h = list(other)
            for _ in range(i):
                h.remove(f)
            if allocate(tuple(h), n-1):
                return True
    return False


def short(a):
    if 7 in a and not any(f % 7 == 0 and f > 21 and a.count(f) >= 2 for f in a):
        return False
    n = a.count(6)
    if not n:
        return True
    if n >= 4 or n == 3 and any(f % 4 == 0 for f in a):
        return False
    other = tuple(f for f in a if f != 6)
    for i in range(1+n//2):
        if i and any(f % 4 == 0 for f in a) and not any(
                f % 2 == 0 and other.count(f) >= 2 for f in other):
            continue
        if allocate(other, n-2*i):
            return True
    return False


@cache
def inert(f):
    return tuple(p for p in primes(f) if p > 2 and p % 5 in (2, 3) and valuation(f, p) == 1)


def initial(a=(), x=Q(1)):
    if len(a) == 5:
        if not short(a):
            return
        if any(sum(g % p == 0 for g in a) == 1 for f in a for p in inert(f)):
            return
        if 5 in a and not near_five(x, K, 1):
            return
        yield a, x
        return
    end = Q(336, 1000) if a.count(5) == 1 and a[-1] > 5 else Q(391, 1000)
    hi = 1999 if x <= end else min(1999, (5-len(a))//(x-end))
    for f in range(a[-1] if a else 4, hi+1):
        if (f == 4 and a) or (f == 5 and a.count(5) == 2):
            continue
        if a == (4, 5, 5) and f > 42:
            break
        t = a+(f,)
        y = x-Q(1, f)
        if len(t) == 5 and t.count(5) == 1 and y > Q(336, 1000):
            continue
        yield from initial(t, y)


@cache
def score(f, m, L):
    r = range(-2*(isqrt(8*m*f)//2), 2*(isqrt(8*m*f)//2)+1, 2) if f % 2 == 0 else [m]
    if f == 4:
        r = [0, 2]
    return [(w, w*L//f, w*w*L//(f*m), 2*w*w*L*L//(m*f*f))
            for w in r if 2*w*w <= m*f*f]


def coarse(a, x):
    # Scale the three indicator sums by L, L and L^2.
    L = lcm(*(f*a.count(f) for f in a))
    A = sorted(set(a))
    limits = [score(f, a.count(f), L) for f in A]
    s = x-Q(1, K)
    M = 2-2*s*s-4*sum(Q(1, f*f) for f in a)
    assert s > 0 and M > 0
    bottom = max(Q(-451, 1000), 2*s-1-Q(3, 1000), -2*x-Q(3, 1000),
                 -3+4*s+4*(1-x)**2/M-Q(3, 1000), 3*(1-M/2)-1-x-Q(3, 1000))
    top = min(Q(451, 1000), Q(1345, 1000)-4*s)
    if a.count(5) == 2 and 2*s > Q(448, 1000):
        top = min(top, Q(451, 1000)-2*s)
    lo = -((-bottom*L)//1)
    hi = (top*L)//1
    if hi < lo:
        return
    pos = {f: i for i, f in enumerate(A)}
    for ys in product(*limits):
        q = L-sum(z[1] for z in ys)
        if lo <= q <= hi and sum(z[2] for z in ys) <= 8*L and sum(z[3] for z in ys) <= L*L:
            b = tuple(Q(ys[pos[f]][0], a.count(f)) for f in a)
            if extra(a, b, x, K):
                yield b


def wide(a, c):
    for h in product(*(small_orbits(g, a.count(g)) for g in sorted(set(a)))):
        w = tuple((g, d) for g, block in zip(sorted(set(a)), h) for d in block)
        if a.count(5) == 2 and (5, 5) not in w:
            continue
        if sf(prod(g//-d for g, d in w if d < 0)) == 1:
            yield w


def v2(i):
    assert i
    i = abs(i)
    return (i & -i).bit_length()-1


def rat2(q):
    return v2(q.numerator)-v2(q.denominator)


@cache
def choices(f, d):
    n = 1+(d != 1)
    r = isqrt(8*n*f)//2
    return [b for b in range(-2*r, 2*r+1, 2) if 2*b*b <= n*f*f
            and (d not in (8, -8) or f != 8 or b % 4 == 0)]


@cache
def variants(w, z):
    if len(w) == 1:
        return [(z,)] if z in choices(*w[0]) else []
    return [(b,)+y for b in choices(*w[0]) for y in variants(w[1:], z-b)
            if w[0] != w[1] or b <= y[0]]


def splits(a, w, b):
    data = []
    for f in sorted(set(a)):
        R = tuple(g for g in w if g[0] == f)
        if f % 2:
            data.append([tuple(1+(d != 1) for _, d in R)])
            continue
        L = variants(R, int(a.count(f)*b[a.index(f)]))
        if not L:
            return
        data.append(L)
    for z in product(*data):
        r = sum(z, ())
        n = sum(Q(y*y, f*(1+(d != 1))) for y, (f, d) in zip(r, w))
        a0 = 2*sum(Q(y*y, f*f*(1+(d != 1))) for y, (f, d) in zip(r, w))
        if n <= 8 and a0 <= 1:
            yield r


def common(P):
    for (f, d, b), (g, h, t) in combinations(P, 2):
        if d == h == 1 and (f+g-2*(b-t)) % 8:
            return False
        if f == 4 and g == 8 and abs(h) == 8:
            return False
    return True


def blocks(a, w, C, b):
    """Use the Perron group and the union of all complementary groups.
    The case of a split dyadic pair can be omitted from this test.
    """
    J = [(f, d, y) for (f, d), y in zip(w, b) if f % 2 == 0]
    if any(d % 8 == 1 and d != 1 for f, d, y in J):
        return True
    two = a[0] == 4 and b[0] == 2
    for n in range(len(J)+1):
        for H in combinations(range(len(J)), n):
            if two and 0 not in H:
                continue
            P = tuple(J[i] for i in H)
            if not common(P) or any(d == 1 and f % 4 == 2 for f, d, y in P):
                continue
            G = [e for j, e in enumerate(J) if j not in H]
            s = sum(Q(1+(d != 1), f) for f, d, y in G)
            t = sum(Q(y-1-(d != 1), f) for f, d, y in G)
            v = sum((1+(d != 1))*v2(f)-v2(d) for f, d, y in G)
            if not t and (not s or rat2(s) >= 0) and v % 2 == 0:
                return True
            if not t or abs(t) > Q(3, 1000) or not s:
                continue
            j = -rat2(t)
            if j > 0 and j == -rat2(s) and not (j+v) % 2 and not (j-v2(C)) % 2:
                return True
    return False


def collect(verbose=False):
    # For preliminary tests a cubic at nine can be replaced by three
    # rational axes: they have the same summed weight and square class,
    # and no test on axes of valuation one is made at nine.
    cnt = Counter()
    ans = defaultdict(set)
    mult = set()
    for a, x in initial():
        cnt[0] += 1
        if verbose and cnt[0] % 500 == 0:
            print("running", cnt)
        mult.update((f, a.count(f)) for f in a if a.count(f) >= 3)
        F = list(fields(a, 5, wide))
        if not F:
            continue
        cnt[1] += 1
        for b in coarse(a, x):
            cnt[2] += 1
            for w, C in F:
                for z in splits(a, w, b):
                    if blocks(a, w, C, z):
                        ans[a, w, C].add(z)
    print("  multiplicities", sorted(mult))
    print("  prefixes, fields possible, indicator means, data",
          cnt[0], cnt[1], cnt[2], len(ans), sum(map(len, ans.values())))
    return ans


def image(w, F):
    # Keep one integral vector per power of the basis of each field.
    rows = []
    j = 0
    for f, d in w:
        if d == 1:
            rows.append(F[j])
        elif d == 0:
            rows.extend((F[j], F[j+1], tuple((y+z)//2 for y, z in zip(F[j+1], F[j+2]))))
        else:
            rows.append(tuple((x-y)//2 for x, y in zip(F[j], F[j+1])) if d % 4 else F[j])
            rows.append(F[j+1])
        j += 1+(d != 1)+(d == 0)
    return list(zip(*rows))


def lattice(w, F):
    """The image of the integral ring on the five rows must be a ring."""
    def mult(v, u):
        r, i = [], 0
        for _, d in w:
            if d == 1:
                r.append(v[i]*u[i])
                i += 1
            elif d == 0:
                a, b, c = v[i:i+3]
                e, f, g = u[i:i+3]
                r.extend([a*e+2*b*f+2*c*g-b*g-c*f,
                          b*e+a*f+b*g+c*f-c*g, a*g+c*e+b*f-c*g])
                i += 3
            else:
                a, b = v[i:i+2]
                e, f = u[i:i+2]
                r.extend([a*e+d//4*b*f, a*f+b*e+(d % 4)*b*f])
                i += 2
        return r

    E = image(w, F)
    X = [list(y) for y in E]
    for i in range(5):
        for j in range(i+1, 8):
            while X[j][i]:
                h = X[i][i]//X[j][i]
                X[i], X[j] = X[j], [a-h*b for a, b in zip(X[i], X[j])]
        assert X[i][i]
    for i in range(1, 8):
        for j in range(i, 8):
            v = mult(E[i], E[j])
            for k in range(5):
                h, r = divmod(v[k], X[k][k])
                if r:
                    return False
                v = [a-h*b for a, b in zip(v, X[k])]
    return True


def cubic_frames(w, b):
    from pustatic import extend, pair, usable
    assert all(d in (0, 1) for f, d in w)
    t = w.index((9, 0))
    # Start with the cubic rows so that the two small norms come first.
    order = (t,)+tuple(j for j in range(len(w)) if j != t)

    def rest(rows, m):
        if m < len(order):
            f, d = w[order[m]]
            for q in extend(rows, 1, f):
                yield from rest(rows+(q,), m+1)
            return
        if not usable(rows):
            return
        F = rows[3:t+3]+rows[:3]+rows[t+3:]
        for e in product((-1, 1), repeat=7):
            v = (1,)+e
            if tuple(pair(x, v) for x in F) == b[:t]+(1, 0, 0)+b[t+1:]:
                yield F
                return
    for x in extend((), 1, 3):
        for y in extend((x,), 0, 2):
            for z in extend((x, y), 0, 6):
                if all((a+b) % 2 == 0 for a, b in zip(y, z)):
                    yield from rest((x, y, z), 1)


def getframes(A):
    from pustatic import indicators, blocks as grouped
    out = set()
    count = Counter()
    for (a, w, C), B in sorted(A.items()):
        # Inert unramified pairs of valuation one at two need
        # distinct nonrational partners.
        if (6, -3) in w and (30, -15) in w:
            assert a == (4, 6, 6, 30, 30)
            continue
        if (10, 5) in w and a == (4, 6, 10, 10, a[-1]) and a[-1] > 10:
            continue
        assert all(d == 1 or d % 8 != 1 for f, d in w if f % 2 == 0)
        if w.count((9, 1)) >= 3:
            j = w.index((9, 1))
            v = w[:j]+((9, 0),)+w[j+3:]
            for t in B:
                b = t[:j]+(3,)+t[j+3:]
                for F in cubic_frames(v, b):
                    count[1] += 1
                    if lattice(v, F):
                        out.add((a, v, C, F))
        for _, pairs in indicators(w).items():
            for F, t in pairs:
                if t not in B:
                    continue
                G = grouped(w, F, t)
                if sum(abs(z) >= Q(3, 1000) or (not z and s.denominator % 2 == 0)
                       for _, s, z in G) > 1:
                    continue
                count[0] += 1
                if lattice(w, F):
                    out.add((a, w, C, F))
    print("  ordinary and cubic frame records, distinct closed images",
          count[0], count[1], len(out))
    return out


def finish(rows):
    from pumidproduct import coordinates, divisors, norm_four, product_bound
    from puquadratic import info, trseq
    cases = set()
    small = 0
    bounds = []
    for a, w, C, F in sorted(rows):
        V, P, I = coordinates(F)
        if len(I) == 3:
            assert a == (4, 8, 8, 16, 16) and C in (2, 10)
            assert V == ((0, 0, 1), (0, 1, 1), (0, 1, 1), (0, -2, 0),
                         (1, 0, 0), (0, 1, 0), (0, -2, -1), (0, 1, 0))
            small += 1
            continue
        B = sf(5*C*prod(a)*prod(abs(d) or 1 for f, d in w))
        x = P[0][0]
        assert not norm_four(5, a, C, x, B) and 4*x.denominator**2 < K
        cases.add((a, C, B))
        bounds.append(product_bound(F, True))
    print("  short support, triples and product bounds", small, len(cases),
          max(k for k, t in bounds), max(t for k, t in bounds))
    assert all(k < 10**13 and t < 10**35 for k, t in bounds)
    trials = 0
    for a, C, B in sorted(cases):
        x = 1-sum(Q(1, j) for j in a)
        for n, T in trseq(5, 10**35):
            if (T-2) % lcm(*a, C):
                continue
            A, J, Y, M = info(T, 5)
            if Y != B:
                continue
            for j in divisors(J, isqrt(10**13//C)):
                k = C*j*j
                if not K <= k < 10**13 or (T-2) % k:
                    continue
                trials += 1
                assert M % (x*k-1) != 0, (a, C, B, n, k)
    print("  symbolic last length: unit trials and integral scales", trials, 0)


def run():
    finish(getframes(collect()))


if __name__ == "__main__":
    run()
