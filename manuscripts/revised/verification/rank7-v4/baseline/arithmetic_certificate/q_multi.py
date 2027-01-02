"""Five static codegrees, including at least two fours.

Run with Python 3.10 or later. All tests use integers and rational numbers.
Cases are tuples (kind, f, h, k, ...). The tail is empty for A, the extra
codegree for M, both extra codegrees for R, and (c, m, multiplier) for K.
A frame uses the four coordinates X, W1, W2, W3 with X counted twice.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, lcm, prod

import q_static as qs
from small_rows import sphere

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

@cache
def T(c, n):
    return qs.trace(qs.unit(c), n)


def B(c, n):
    return qs.normclass(c) if n % 2 else 1


@cache
def C(c, n):
    a = isqrt((T(c, n)+2)//B(c, n))
    assert B(c, n)*a*a == T(c, n)+2
    return a


@cache
def rho(c, n):
    return Q(T(c, n)-2, T(c, n)+2)


@cache
def mass(fs):
    return qs.mass((4, 4, *fs))


def harmonic(s, count, first, multiple=0):
    """All ordered unit fraction denominators, optionally dividing multiple."""
    if count == 1:
        d = s.denominator
        if s.numerator == 1 and d >= first and multiple % d == 0:
            yield (d,)
        return
    lo, hi = max(first, int(1/s)+1), int(count/s)
    for a in (qs.divisors(multiple) if multiple else range(lo, hi+1)):
        if lo <= a <= hi:
            for v in harmonic(s-Q(1, a), count-1, a, multiple):
                yield (a, *v)


def root_sum(a, x, y):
    """Check a <= sqrt(x) + sqrt(y) exactly."""
    return a <= 0 or a*a <= x+y or (a*a-x-y)**2 <= 4*x*y


def index_bound(c, m, s):
    if c == 8:
        return 64*s**3*rho(c, m)**2*T(c, m) <= 196
    return root_sum(1, Q(2 if c % 2 else 8, c), 196*s/T(c, m))


def quadratic_cases():
    tiny = [(f, h, k) for f in range(4, 7) for h in range(f, 11)
            for k in range(h, 41) if 0 < mass((f, h, k)) < Q(1, 40)]
    assert min(map(mass, tiny)) == Q(1, 420)
    for c in filter(qs.fundamental, range(5, 400)):
        for m in range(1, 17):
            if not index_bound(c, m, Q(1, 420) if c == 8 else Q(1, 2)):
                break
            a = C(c, m)
            for v in tiny:
                s = mass(v)
                b = a/s
                if b % 1 or not index_bound(c, m, s) or 2*c*s*s*rho(c, m) > 1:
                    continue
                if not 2*b*B(c, m) % lcm(4, *v):
                    yield ('K', *v, c, m, int(b))
            if c == 8 and not index_bound(c, m, Q(1, 40)):
                continue
            for b in range(2*a+1, 40*a+1):
                s = Q(a, b)
                L = 2*B(c, m)*b
                if L % 4 or 2*c*s*s*rho(c, m) > 1 or not index_bound(c, m, s):
                    continue
                for v in harmonic(Q(1, 2)-s, 3, 4, L):
                    yield ('K', *v, c, m, b)


def cases():
    for f, h in ((5, 10), (6, 6), (8, 4)):
        for k in range(4, 1024):
            yield ('A', f, h, k)
    for v in harmonic(Q(1, 4), 3, 5):
        for i, H in enumerate(v):
            if H % 2 == 0:
                f, h = v[:i]+v[i+1:]
                for k in range(4, 1024):
                    yield ('M', f, h, k, H)
    for v in harmonic(Q(1, 2), 5, 4):
        for i, j in combinations(range(5), 2):
            a, b = v[i], v[j]
            w = tuple(v[l] for l in range(5) if l not in (i, j))
            if not (a % 2 or b % 2 or 2*lcm(a, b) % lcm(4, *w)):
                yield ('R', *w, a, b)
    yield from quadratic_cases()


def scale_lcm(t, c, parity):
    L = lcm(4, *t[1:4])
    if t[0] != 'K':
        return lcm(L, *t[4:])
    b = B(c, t[5])
    return lcm(L, t[6]*b//gcd(b, B(c, parity)))


@cache
def conductors():
    groups = defaultdict(list)
    for c in filter(qs.fundamental, range(5, 4097)):
        for p in (0, 1):
            groups[qs.sf(c*B(c, p))].append((c, p))
    return groups


@cache
def base_fields(fs, pairing, fixed):
    """Group by discriminant squareclass. Keep (degree, discriminant, codegree)
    of the nonrational orbit, or (1, 1, 0) for three rational rows.
    """
    s = mass(fs)
    if s <= 0:
        return ()
    assert s >= Q(1, 420)
    L = lcm(4, *fs)
    g = gcd(int(s*L), L)
    if g & (g-1):
        return ()
    cmax = int((1/s+2)**2)
    groups = defaultdict(list)
    for factors in qs.fields(fs):
        r, e, G = next((f for f in factors if f[0] > 1), (1, 1, 0))
        if pairing and (r == 3 or r == 2 and pairing != G):
            continue
        key = qs.sf(prod(fs)*(abs(e) if r == 2 else 1))
        groups[key].append((r, e, G))
    out = []
    for key, types in groups.items():
        for c, p in conductors().get(key, ()):
            if c > cmax:
                break
            if fixed and fixed != c:
                continue
            starts = qs.starts(c, (4, 4, *fs), p)
            if starts:
                out.append((c, p, types, min(starts)[0]))
    return out


def arithmetic(t, fs, s):
    pairing = 0
    if t[0] == 'A':
        pairing = -1
    if t[0] == 'M':
        pairing = t[1] if t[1] == t[2] else -1
    fixed = t[4] if t[0] == 'K' else 0
    for c, p, types, first in base_fields(fs, pairing, fixed):
        L = scale_lcm(t, c, p)
        extra = s*s*rho(c, t[5]) if t[0] == 'K' else 0
        if c*(s*s+extra-Q(4, L*L)) > 1:
            continue
        if not list(qs.heights(T(c, 1), int(s*L), lcm(4, *fs), p)):
            continue
        yield c, p, types, first, L


SUPPORT = ((1, -1, 0, 0, 0, 0, 0), (0, 0, 1, -1, 0, 0, 0))


def expand(x, t=1):
    return (t, t, x[0], *x)


@cache
def vectors(n, t=1, *rows):
    return tuple((x[2], *x[4:]) for x in sphere(SUPPORT+rows, n, t))


def dot(x, y):
    return x[0]*y[0]+sum(a*b for a, b in zip(x, y))


def ordered(*rows):
    cols = list(zip(*rows))[1:]
    return cols == sorted(cols)


def frames(fs, e, G):
    if not e:
        f, h, k = fs
        for a in vectors(f):
            if not ordered(a):
                continue
            for b in vectors(h, 1, expand(a)):
                if not ordered(a, b):
                    continue
                for w in vectors(k, 1, expand(a), expand(b)):
                    if ordered(a, b, w):
                        yield (f, a), (h, b), (k, w)
        return
    # Quadratic pair (a +/- b sqrt(e))/2, after the rational row w.
    f = sum(fs)-2*G
    for b in vectors(2*G//abs(e), 0):
        if not ordered(b) or e < 0 and (b[0] or b[2] or b[1]+b[3]):
            continue
        for a in vectors(2*G, 2, expand(b, 0)):
            if any((x-e*y) % 2 for x, y in zip(a, b)):
                continue
            if not ordered(b, a) or e < 0 and a[1] != a[3]:
                continue
            for w in vectors(f, 1, expand(b, 0), expand(a, 2)):
                if ordered(b, a, w):
                    yield (f, w), (G, a), (G, b)


def det(a, b, c):
    return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))


def direction(rows):
    v = [(-1)**i*(2 if i else 1)*det(*(x[:i]+x[i+1:] for _, x in rows))
         for i in range(4)]
    if min(v) < 0 < max(v):
        return
    d = gcd(*v)
    return tuple(abs(x)//d for x in v)


def static(rows, e, t):
    if not e:
        return sum(Q(prod(x[i] for i in t), g) for g, x in rows)
    (f, x), (G, a), (_, b) = rows
    w = prod(a[i] for i in t)+e*sum(a[t[i]]*b[t[i-1]]*b[t[i-2]] for i in range(3))
    return Q(prod(x[i] for i in t), f)+Q(w, 4*G)


def products(rows, e, s, v, H, N):
    # The constant and linear terms in the height j, and its congruence.
    vals = {}
    r, m = 0, 1
    for t in combinations_with_replacement(range(4), 3):
        x = (static(rows, e, t)+s*prod(H[i] for i in t)
             + sum(H[t[i]]*v[t[i-1]]*v[t[i-2]] for i in range(3))/N)
        y = prod(v[i] for i in t)/(s*N)
        if y == 0 and x < 0 or y.denominator % x.denominator:
            return
        q = y.denominator
        b = -int(x*q)*pow(y.numerator, -1, q) % q
        crt = qs.crt(r, m, b, q)
        if not crt:
            return
        r, m = crt
        vals[t] = x, y
    assert m == (s*N).numerator
    return r, m, vals


def indicators(rows, e, v, H, coeff, j):
    dual = (0, 3, 2, 1) if e < 0 else (0, 1, 2, 3)

    def force(i):
        for k in range(4):
            x, y = coeff[tuple(sorted((k, dual[k], i)))]
            if (x+y*j) % 2:
                return True
        return False

    pos = []
    for i in range(4):
        if dual[i] != i:
            pos.append([0])
        elif i == 0 and v[i] == 0 and H[i] == 1:
            pos.append([0, 1])
        else:
            pos.append(([0] if i == 0 else [])+([1] if force(i) else [1, -1]))
    for z in product(*pos):
        if e:
            (f, x), (G, a), (_, b) = rows
            if f % 2 and 2+dot(x, z) != 1:
                continue
            if G % 2 and (4+dot(a, z) != 2 or dot(b, z)):
                continue
        elif any(f % 2 and 2+dot(x, z) != 1 for f, x in rows):
            continue
        yield z


@cache
def lines(fs, e, G):
    s = mass(fs)
    out = []
    for rows in frames(fs, e, G):
        v = direction(rows)
        if v is None:
            continue
        H = tuple(-sum(Q(x[i], f) for f, x in rows[:2 if e else 3])/s
                  for i in range(4))
        if any(v[i] == 0 and (H[i] < 1 or H[i] % 1 or i and H[i] % 2)
               for i in range(4)):
            continue
        N = dot(v, v)
        if (N/s) % 1 or (16*prod(fs)*s) % N or (lcm(4, *fs)**2*s) % N:
            continue
        opts = products(rows, e, s, v, H, N)
        if not opts:
            continue
        r, m, coeff = opts
        for j in (r, r+m):
            for z in indicators(rows, e, v, H, coeff, j):
                q = s*(2+dot(H, z))
                if e:
                    (f, x), (b, y), _ = rows
                    ys = [(f, Q(2+dot(x, z), f))]
                    cost = 2*ys[0][1]**2+Q(4+dot(y, z), b)**2
                else:
                    ys = [(f, Q(2+dot(x, z), f)) for f, x in rows]
                    cost = 2*sum(y*y for _, y in ys)
                if q*q+cost <= 1:
                    out.append((j, 2*m, coeff, v, H, N, z, q, dot(v, z),
                                rows, ys, 1-q*q-cost))
    return out


def minimum_mean(t, s):
    if t[0] == 'A':
        plus, minus = 0, Q(1, 2)
    elif t[0] == 'M':
        plus, minus = Q(4, t[4]**2), Q(1, 3)
    else:
        plus, minus = 2*s*s, Q(1, 2)
    rest = Q(3, 2)-2*s*s-4*sum(Q(1, f*f) for f in t[1:4])-plus-minus
    if rest <= 0:
        return 2
    x = 1-s-minus
    return 1-4*x+4*x*x/rest


def compatible(t, v, H, z, q, ys, budget):
    if 4 in t[1:4]:
        if v[0] or H[0] != 1 or z[0] != 1:
            return False
        # Case A is exhausted before imposing this bound on the others.
        if t[0] != 'A' and q < Q(3, 5):
            return False
    if t[0] == 'A':
        return any(t[1] == f and t[2] == h and i != j and 2*y+w == 0
                   for i, (f, y) in enumerate(ys) for j, (h, w) in enumerate(ys))
    if t[0] == 'M':
        return z[0] != 0 and any(f == t[3] and 2*(1-q-y)**2 <= budget for f, y in ys)
    if t[0] == 'R' and not v[0] and H[0] == 1 and any(f % 4 for f in t[4:]):
        return False
    return (1-q)**2 <= budget


def dimensions(v, H, j, N, s, triple):
    tr = [2*a+x*j/s for x, a in zip(v, H)]
    nm = [a*a+a*x*j/s-x*x/(s*N) for x, a in zip(v, H)]
    if tr[0] % 2 or nm[0] % 2 != 1:
        return False
    if any(x % 2 or y % 4 for x, y in zip(tr[1:], nm[1:])):
        return False
    return not triple or sum(tr[i] % 4 == nm[i] % 16 == 0 for i in (1, 2, 3)) >= 2


LIMIT = 32
ERROR = Q(1, 10**5)


def indices(t, c, p, s, L):
    for n in range(p or 2, LIMIT, 2):
        if t[0] == 'K' and n < t[5]:
            continue
        if C(c, n) % (L*s) or (T(c, n)-2) % lcm(4, *t[1:4]):
            continue
        if c*s*s*rho(c, n) <= 1:
            yield n


def operators(c):
    if c % 2:
        eta = 1 if c % 8 == 1 else -1
        return [(0, Q(1, c)), (-2*eta, Q(4, c)), (-4*eta, Q(9, c))]
    return [(A, Q(4, c)) for A in (0, 2, -2)]


def fourier(t, c, n, s, q, offset=0):
    for A, upper in operators(c):
        if n:
            lhs = (A*s+q-offset)**2*rho(c, n)
        else:
            lhs = max(0, abs(A*s+q)-ERROR)**2
        if lhs > upper:
            return False
        if t[0] == 'K':
            m = t[5]
            error2 = 4*(7 if n == m else 16)*s/T(c, m)
            if not root_sum(1-q-abs(A)*s, upper-lhs, error2):
                return False
    return True


def final_row(t, fs, c, n, j, e, rows, v, H, z):
    """Check the entire output, including the auxiliary character entries."""
    assert j == 1 and t[0] in 'RK'
    if fs == (6, 6, 12):
        assert (c, n, e) == (12, 2, 0)
        assert v in ((0, 0, 0, 1), (0, 0, 1, 0))
        order = (0, 1, 2, 3) if v[-1] else (0, 1, 3, 2)
        assert tuple(H[i] for i in order) == (1, 2, 2, 0)
        assert sorted((f, tuple(x[i] for i in order)) for f, x in rows) == [
            (6, (-1, -1, 1, 0)), (6, (1, -1, -1, 0)), (12, (-1, 2, -2, 0))]
        assert z in ((0, 1, 1, 1), (1, 1, 1, 1))
        return
    assert fs in ((8, 8, 8), (8, 8, 16)) and abs(e) == 8
    assert rows[1:] == ((8, (-2, 0, 0, 0)), (8, (0, -1, 0, 1)))
    if fs[-1] == 8:
        assert (c, n, v, H) == (5, 3, (0, 1, 0, 1), (1, 0, 2, 0))
        assert rows[0] == (8, (1, 0, -2, 0))
        assert z in ((0, 0, 1, 0), (0, -1, 1, 1), (0, 1, 1, -1),
                     (0, 1, 1, 1), (1, 1, 1, 1))
    else:
        assert (c, n, v, H) == (8, 2, (0, 1, 2, 1), (1, Q(-2, 3), Q(2, 3), Q(-2, 3)))
        assert rows[0] == (16, (1, 2, -2, 2))
        assert t[4:] in ((8, 16), (8, 2, 32))
        assert z == ((0, 0, 1, 0) if e < 0 else (1, 1, 1, 1))


def verify():
    counts = Counter()
    cubic, outputs = set(), set()
    klein = Counter()
    for t in sorted(set(cases())):
        name = t[0]
        fs = tuple(sorted(t[1:4]))
        s = mass(fs)
        if s <= 0:
            continue
        counts[name, 0] += 1
        for c, p, types, first, L in arithmetic(t, fs, s):
            counts[name, 1] += 1
            lower = minimum_mean(t, s)
            ns = list(indices(t, c, p, s, L))
            for degree, e, G in types:
                if degree == 3:
                    cubic.add(G)
                    codegrees = (4, 4, *fs)
                    top = qs.inverse_bound(c, codegrees, first)
                    assert G % 2 and 1-Q(3, G) > qs.bounds(c, codegrees, s, s, top)[1]
                    continue
                if degree == 1:
                    e = 0
                for line in lines(fs, e, G):
                    r, m, coeff, v, H, N, z, q, R, rows, ys, budget = line
                    if q < lower or not compatible(t, v, H, z, q, ys, budget):
                        continue
                    counts[name, 2] += 1
                    assert not fourier(t, c, 0, s, q)
                    for n in ns:
                        j2 = s*(T(c, n)-2)/N
                        j = isqrt(int(j2))
                        if j*j != j2 or (j-r) % m:
                            continue
                        if not fourier(t, c, n, s, q, 2*R*s/(j*N)):
                            continue
                        if any(x+y*j < 0 for x, y in coeff.values()):
                            continue
                        if not dimensions(v, H, j, N, s, False):
                            continue
                        if fs[0] == 4 and not dimensions(v, H, j, N, s, True):
                            klein[fs] += 1
                            continue
                        counts[name, 3] += 1
                        final_row(t, fs, c, n, j, e, rows, v, H, z)
                        outputs.add((t, c, n))
    assert klein == {(4,16,16):4, (4,32,32):2}
    print("Eliminated by the mixed bicharacter test", dict(klein))
    assert cubic == {7, 13}
    assert outputs == {
        (('K', 6, 6, 12, 12, 2, 48), 12, 2),
        (('K', 8, 8, 8, 5, 1, 8), 5, 3),
        (('K', 8, 8, 8, 5, 3, 16), 5, 3),
        (('K', 8, 8, 16, 8, 2, 32), 8, 2),
        (('R', 6, 6, 12, 16, 48), 12, 2),
        (('R', 6, 6, 12, 24, 24), 12, 2),
        (('R', 8, 8, 8, 16, 16), 5, 3),
        (('R', 8, 8, 16, 8, 16), 8, 2),
    }
    report = {name: tuple(counts[name, i] for i in range(4)) for name in 'AMRK'}
    assert report == {
        'A': (3050, 170, 0, 0), 'M': (57120, 567, 491, 0),
        'R': (2282, 1954, 1756, 15), 'K': (2369, 115, 534, 13),
    }
    print('q_multi', report)


if __name__ == '__main__':
    verify()

