"""Quadratic descent in rank seven. Run with Python 3.10 or later.

All comparisons are exact. The large-exponent calculation generates
dimension data first. The same signed/ordinary completion, including
all character multiplicities, is then used at every height.

A base (n,e,q,k) has k_E=k, k_D=k/q. A pair (i,l) has k_F=k/l.
All reciprocal masses in the integer loops are measured in units 1/k.
"""
from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache, lru_cache
from itertools import product
from math import gcd, isqrt, lcm, prod

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

@lru_cache(maxsize=4000)
def factors(x):
    assert x > 0
    ans = []
    p = 2
    while p*p <= x:
        exponent = 0
        while x % p == 0:
            x //= p
            exponent += 1
        if exponent:
            ans.append((p, exponent))
        p += 1 if p == 2 else 2
    if x > 1:
        ans.append((x, 1))
    return tuple(ans)


def squarefree_part(x):
    return prod(p for p, exponent in factors(x) if exponent % 2)


def fundamental(x):
    if x in (0, 1):
        return False
    if x % 4 == 0 and x//4 % 4 in (2, 3):
        x //= 4
    elif x % 4 != 1:
        return False
    return squarefree_part(abs(x)) == abs(x)


@lru_cache(maxsize=4000)
def divisors(x):
    values = [1]
    for p, exponent in factors(x):
        values = [d*p**j for d in values for j in range(exponent+1)]
    return tuple(sorted(values))


def square(x):
    return x >= 0 and isqrt(x)**2 == x


def ceil_ratio(a, b):
    return -(-a//b)


class Field:
    def __init__(self, c, trace):
        self.c = c
        self.g = gcd(c, 2)
        self.h = gcd(c, 4)
        self.b = squarefree_part(trace+2)
        assert c % self.b == 0
        self.T = [2, trace]
        while self.T[-1] < 10**120:
            self.T.append(trace*self.T[-1]-self.T[-2])
        self.B = [self.b if i % 2 else 1 for i in range(len(self.T))]
        self.C = [isqrt((x+2)//b) for x, b in zip(self.T, self.B)]
        assert all(b*z*z == x+2 for b, z, x in zip(self.B, self.C, self.T))
        self.f = [(x-2)*z for x, z in zip(self.T, self.C)]
        self.rho = [Q(x-2, x+2) for x in self.T]
        # c divides the norm. For a pair of K-characters it divides the trace too.
        self.step = [prod(p**ceil_ratio(v-int(b % p == 0), 2)
                          for p, v in factors(c)) for b in self.B]
        self.step2 = [lcm(m, c//gcd(c, b*z))
                      for m, b, z in zip(self.step, self.B, self.C)]

    def parameters(self):
        """All indices n,e and ratios q. Also return d=(alpha-alpha')^2."""
        B, C, T = self.B, self.C, self.T
        # C_e < k < 10^33 in both height ranges.
        assert C[-1] > 10**33
        for gap in range(1, len(T)):
            if T[gap] > 680**2+2:
                break
            for parity in (0, 1):
                bn, be = B[parity], B[(parity-gap) % 2]
                step = bn//gcd(bn, be)
                for q in range(step, isqrt(679*bn//be)+1, step):
                    a = q*q*be//bn
                    d = a*(T[gap]-2)
                    if d >= 680**2 or a*a+1 >= a*T[gap]:
                        continue
                    assert d % self.c == 0 and square(d//self.c)
                    # T_n <= T_e T_gap < 10^75.
                    for n in range(gap+(parity-gap) % 2, len(T), 2):
                        e = n-gap
                        if C[e] >= 10**33:
                            break
                        assert T[n] < 10**75
                        if q*C[n] >= 340*C[e]:
                            continue
                        if self.c*(T[n]-2)*q*q >= self.g*B[n]*(340*C[e])**2:
                            continue
                        yield n, e, q, d

    def scale_step(self, n, e, q):
        return lcm(self.step2[e], q*self.step2[n], 2*q//gcd(2, self.B[n]))

    def admissible(self, n, e, q, k):
        if k % self.scale_step(n, e, q) or not q*self.C[n] < k < 340*self.C[e]:
            return False
        nd, ne = self.B[n]*(k//q)**2, self.B[e]*k*k
        assert ne % nd == 0 and ne//nd < 680
        # ne/nd < 680, so each of its prime valuations is at most nine.
        if nd % 2 or pow(nd, 10, ne):
            return False
        if self.C[n]*self.B[n]*(k//q) < 8:  # D >= 7, D' > 1
            return False
        scale = self.b*k*k
        ordinary = self.energy(n, q)
        signed = self.energy(e, 1)
        return (ordinary*self.c <= self.g*scale and signed*self.c <= self.h*scale
                and (2*ordinary+signed)*self.c <= 4*scale)

    def energy(self, i, r):
        """Contribution to H, in units of 1/(B_1 k^2)."""
        return (self.T[i]-2)*r*r*(self.b//self.B[i])


def fields():
    # The least solution with T_1 >= 3 gives the first totally positive unit.
    for c in range(5, 2151):
        if not fundamental(c):
            continue
        limit = min(680**2+2, 1+5*680**2*gcd(c, 2)//c)
        for v in range(1, limit//isqrt(c)+1):
            x = c*v*v+4
            if x > limit**2:
                break
            if square(x):
                yield Field(c, isqrt(x))
                break


def denominator(f, e, d):
    # Three integral traces, isolating the E orbit.
    b = f.B[e]
    z = isqrt((d//b)*(f.T[e]-2))
    assert d % b == 0 and z*z*b == d*(f.T[e]-2)
    return gcd(d//b, z, f.f[e])


def large_one(f, n, e, q, d):
    """One supplement. V has rational evaluations at the three static rows."""
    B, C, T, W = f.B, f.C, f.T, f.f
    # rho_n > .999, hence s < 1/1.99.
    lo = 199*q*C[n]//100
    g = denominator(f, e, d)
    if lo > 4*d*d*g*g:
        return
    for j in range(n-1, 1 if f.c < 13 else 0, -1):
        if C[j]*g <= q*C[n]-C[e]:
            # C_j need not be monotone across the two parities.
            continue
        for r in divisors(g):
            if C[j]*r <= q*C[n]-C[e] or r*B[e] % B[j]:
                continue
            m = r*r*B[e]//B[j]
            if m == 1:
                continue
            bound = gcd((4*d*d//B[e])*(m-1), g*(T[e]-T[j]), W[e]+r*W[j])
            if bound < lo:
                continue
            for k in divisors(bound):
                if k < lo or k % r:
                    continue
                if f.admissible(n, e, q, k):
                    yield n, e, q, k


def short_indices(f, n, e, q):
    """The third K-pair. Index 0 allows two equal static codegrees."""
    C, T, c = f.C, f.T, f.c
    # A/B is a lower bound on the mass of the three pairs.
    a, b = (3, 4) if c <= 8 else (2, 3)
    # M/N = rho_e + 2 rho_n (s/t)^2.
    N = (T[e]+2)*f.B[n]
    M = (T[e]-2)*f.B[n]+2*f.B[e]*(T[n]-2)*q*q
    for i in range(n):
        if i > {5: 3, 8: 4, 12: 4}.get(c, 1) or (c >= 13 and i and f.T[i] >= 16):
            break
        if i == 0:
            if c >= 100:  # k_I >= c and 2/k_I > 1/50
                continue
        else:
            j0 = max(i, 2 if c < 13 else 1)
            # x/y = 1/rho_i + 1/rho_{j0}.
            x, y = 2*(T[i]*T[j0]-4), (T[i]-2)*(T[j0]-2)
            if c*a*a*y*(T[e]-2) > f.h*b*b*((T[e]+2)*y+(T[e]-2)*x):
                continue
            if c*a*a*y*M > 4*b*b*(N*y+M*x):
                continue
        yield i, 50*C[i]


@lru_cache(maxsize=3000)
def scale_divisors(x, h, cap):
    """r | x*h and r/gcd(r,x) <= cap. Divisibility by 0 is allowed."""
    if 0 < h <= 10**8:
        short = [d for d in divisors(h) if d <= cap]
    else:
        short = [d for d in range(1, cap+1) if h % d == 0]
    return tuple(sorted({a*b for a in divisors(x) for b in short}))


def large_two(f, n, e, q, d):
    """k=l*k_I, r=k/k_J. Use the determinant bound on l first."""
    B, C, T, W = f.B, f.C, f.T, f.f
    lo = 199*q*C[n]//100
    g = denominator(f, e, d)
    factor = 4*d*d//B[e]
    scale = f.scale_step(n, e, q)
    for i, cap in short_indices(f, n, e, q):
        if lo > 4*d*d*(g*cap)**2*cap:
            continue
        for j in range(n-1, max(i, 2 if f.c < 13 else 1)-1, -1):
            last = min(340*C[e]//C[j], g*cap)
            first = ceil_ratio(lo, 50*C[j])
            if first > last:
                continue
            delta = abs(g*(T[e]-T[j]))
            common = gcd(factor, delta)
            other = delta//common
            if delta and delta*cap < lo:
                continue
            values = scale_divisors(g, abs(T[e]-T[i]), cap)
            start = bisect_left(values, first)
            for r in values[start:]:
                if r > last:
                    break
                if r*B[e] % B[j]:
                    continue
                m = r*r*B[e]//B[j]
                if m == 1:
                    continue
                partial = common*gcd(other, m-1)
                if partial*cap < lo:
                    continue
                bound = gcd(partial, W[e]+r*W[j])
                if bound*cap < lo:
                    continue
                h = r//gcd(r,g)
                for l in divisors(bound):
                    if l*cap < lo or (j == i and r < l) or (W[e]+l*W[i]) % r:
                        continue
                    mass = C[e]+r*C[j]+l*C[i]
                    if mass >= 340*C[e]:
                        continue
                    # k_I is a multiple of h and k/(k-mass) is an integer >= 3.
                    step = lcm(h*l, l*f.step[i], r*f.step[j], scale)
                    moment = W[e]+r*W[j]+l*W[i]
                    if moment % step:
                        continue
                    minimum = ceil_ratio(max(mass+1, lo), step)
                    maximum = min(cap*l, 3*mass//2, 340*C[e]-1)//step
                    for x in range(minimum, maximum+1):
                        k = step*x
                        if moment % k or k % (k-mass):
                            continue
                        if f.admissible(n, e, q, k):
                            yield n, e, q, k


def bases(f, small):
    for n, e, q, d in f.parameters():
        if (f.T[e] <= 5000) != small:
            continue
        if small:
            step = f.scale_step(n, e, q)
            for k in range(step, 340*f.C[e], step):
                if f.admissible(n, e, q, k):
                    yield n, e, q, k
        else:
            yield from large_one(f, n, e, q, d)
            yield from large_two(f, n, e, q, d)


def supplements(f, n, e, q, k, budget, signed):
    """Eligible supplementary pairs grouped by the first W moment."""
    groups = defaultdict(list)
    limit = k-(f.C[e] if signed else 0)
    for i in range(1, n):
        if f.C[i] >= limit or k % f.step[i]:
            continue
        unit = f.energy(i, 1)
        for r in divisors(k//f.step[i]):
            w = r*f.C[i]
            cost = unit*r*r
            if w >= limit or cost > budget:
                break
            if r*f.B[e] % f.B[i] == 0:
                groups[(r*f.f[i]) % k].append((i, r, cost, w))
    return groups


def triples(a, k):
    """Find x <= y <= z dividing k with 1/x+1/y+1/z=a/k."""
    for x in divisors(k):
        if x*a > 3*k:
            return
        if x < 2 or a*x <= k:
            continue
        b = a-k//x
        for y in divisors(k):
            if y*b > 2*k:
                break
            if y < x or b*y <= k:
                continue
            last = b-k//y
            if k % last == 0:
                yield x, y, k//last


def signed_spectra(f, base):
    n, e, q, k = base
    c, B, T, W = f.c, f.B, f.T, f.f
    s, t = f.C[n]*q, f.C[e]
    budget = min(f.h*f.b*k*k//c, 4*f.b*k*k//c-2*f.energy(n, q))-f.energy(e, 1)
    groups = supplements(f, n, e, q, k, budget, True)
    for j, r, cost, v in groups.get(-W[e] % k, ()):
        if (c < 13 and j < 2) or k//r % f.step2[j] or t+v <= s:
            continue
        if W[e]*(T[e]-T[j]) % k:
            continue
        for static in triples(k-v-t, k):
            if static[0] != 2 or 2*s == k:
                yield ((e, 1), (j, r)), static
    for residue, group in groups.items():
        other = groups.get((-W[e]-residue) % k, ())
        for i, l, cost, z in group:
            for j, r, cost2, v in other:
                if (i, l) > (j, r) or (c < 13 and j < 2) or cost+cost2 > budget:
                    continue
                if not s < t+z+v < k or k % (k-t-z-v):
                    continue
                repeat = (i, l) == (j, r)
                if not repeat and (k//l % f.step2[i] or k//r % f.step2[j]):
                    continue
                g = k//(k-t-z-v)
                det = B[e]*B[i]*B[j]*g*c
                if not square(det) and not (repeat and square(det*c)):
                    continue
                if W[e]*(T[e]-T[j])*(T[e]-T[i]) % k:
                    continue
                if g != 2 or 2*s == k:
                    yield ((e, 1), (i, l), (j, r)), (g,)


@cache
def discriminants(g):
    """Signed discriminants of candidate quadratic pairs of static codegree g."""
    return tuple(d for a in divisors(2*g) if a <= g
                 for d in (-a, a) if fundamental(d))


def determinant(f, pairs, static):
    count = Counter(static)
    if any(n >= 4 for n in count.values()):
        return True  # no test here
    # A cyclic cubic field has square discriminant.
    det = prod(f.B[i]*f.c for i, r in pairs)*prod(static)
    options = [(1,)+discriminants(g) for g, n in count.items() if n >= 2]
    if len(set(pairs[1:])) < len(pairs[1:]):
        options.append((1, f.c))
    return any(square(det*abs(prod(x))) for x in product(*options))


@lru_cache(maxsize=20000)
def even_completions(k, mass, slots, previous=4):
    if slots == 0:
        return ((),) if mass == 0 else ()
    if slots == 1:
        if mass <= 0 or k % mass or k//mass < previous or k//mass % 2:
            return ()
        return ((k//mass,),)
    results = []
    for x in divisors(k):
        if x % 2 or x < previous:
            continue
        if x*mass > k*slots:
            break
        if x*mass > k:
            for rest in even_completions(k, mass-k//x, slots-1, x):
                results.append((x,)+rest)
    return tuple(results)


def moment(f, pairs, order):
    return sum(r*f.f[i]*f.T[i]**order for i, r in pairs)


def odd_pairs(f, pairs, k):
    return tuple(sorted((i, r) for i, r in pairs if (k//r*f.B[i]) % 2))


def distinct_row_bound(f, pairs, k):
    counts = Counter(pairs[1:])
    return all(k//r*f.C[i]*f.B[i] >= 2*f.c for (i, r), m in counts.items() if m == 1)


def ordinary_spectra(f, base, signed):
    n, e, q, k = base
    c = f.c
    sp, st = signed
    if not determinant(f, sp, st) or not distinct_row_bound(f, sp, k):
        return
    t0, t1 = moment(f, sp, 0), moment(f, sp, 1)
    assert t0 % k == 0
    if t1 % k:
        return
    odd = tuple(g for g in st if g % 2)
    target = odd_pairs(f, sp, k)
    first = q*f.f[n]
    cost = sum(f.energy(i, r) for i, r in sp)
    budget = min(k*k*f.g*f.b//c, (4*k*k*f.b//c-cost)//2)-f.energy(n, q)
    mass = k-q*f.C[n]-sum(k//g for g in odd)
    if mass <= 0 or budget < 0:
        return
    groups = supplements(f, n, e, q, k, budget, False)

    def pair_sets():
        if first % k == 0:
            yield ()
        for i, l, cost1, w in groups.get(-first % k, ()):
            if w <= mass:
                yield ((i, l),)
        if len(odd) > 1:
            return
        for residue, group in groups.items():
            other = groups.get((-first-residue) % k, ())
            for i, l, cost1, w in group:
                for j, r, cost2, v in other:
                    if (i, l) <= (j, r) and cost1+cost2 <= budget and v+w <= mass:
                        yield ((i, l), (j, r))

    for extra in pair_sets():
        rp = ((n, q),)+extra
        r0, r1 = moment(f, rp, 0), moment(f, rp, 1)
        if r0 < t0 or (r0-t0) % (4*k) or (r1-t1) % (2*k):
            continue
        if not distinct_row_bound(f, rp, k) or odd_pairs(f, rp, k) != target:
            continue
        if f.T[1] % 2 and (sum(i % 3 != 0 for i, r in rp) !=
                            sum(i % 3 != 0 for i, r in sp)):
            continue
        rem = mass-sum(r*f.C[i] for i, r in extra)
        slots = 5-2*len(extra)-len(odd)
        if slots < 0:
            continue
        for evens in even_completions(k, rem, slots):
            rs = tuple(sorted(odd+evens))
            if determinant(f, rp, rs):
                yield rp, rs


def moments_test(f, base, signed, ordinary):
    n, e, q, k = base
    sp, st = signed
    rp, rs = ordinary
    s, t = Q(q*f.C[n], k), Q(f.C[e], k)
    # k_F Tr(beta/F) is a positive integer >= 2/sqrt(B_i).
    if q*f.C[n] + sum(r*((2 if f.B[i] < 4 else 1)-f.C[i])
                      for i, r in sp[1:]) > f.C[e]:
        return False
    L = sum(Q(r*f.C[i], k)**2 for i, r in rp)+sum(Q(2, g*g) for g in rs)
    minimum = max(3*L-1-t, Q(1, 7)-2*t, 1-4*(1-t)+2*(1-t)**2/(1-L))
    return minimum <= t or (minimum-t)**2 <= 6*t*(1-t)


def short_list(f, small, counts):
    choices = set(bases(f, small))
    counts[0] += len(choices)
    for base in sorted(choices):
        for signed in signed_spectra(f, base):
            counts[1] += 1
            for ordinary in ordinary_spectra(f, base, signed):
                counts[2] += 1
                if moments_test(f, base, signed, ordinary):
                    counts[3] += 1
                    yield base, signed, ordinary


def spectra():
    bounds = [[0]*4 for _ in range(2)]
    result = []
    for f in fields():
        for flag, counts in zip((True, False), bounds):
            for base, signed, ordinary in short_list(f, flag, counts):
                result.append((f, base, signed, ordinary))
    print("Small and large height counts", bounds)
    assert bounds == [[136778, 5219, 164, 27], [6623, 729, 4, 0]]
    return result


# Quadratic elements x are stored as x=(a+b sqrt(c))/2.
def conj(x):
    return x[0], -x[1]


def multiply(c, x, y):
    a, b = x
    g, h = y
    real, imag = a*g+c*b*h, a*h+b*g
    assert real % 2 == imag % 2 == 0
    return real//2, imag//2


@cache
def primitive(f, i):
    y = isqrt(f.B[i]*(f.T[i]-2)//f.c)
    assert y*y*f.c == f.B[i]*(f.T[i]-2)
    return f.B[i]*f.C[i], y


@cache
def unit(f, i):
    y = isqrt((f.T[i]**2-4)//f.c)
    assert y*y*f.c == f.T[i]**2-4
    return f.T[i], y


def values(f, pair, mass):
    """beta/P_i = (m + y sqrt(c)/B_i)/2, both embeddings positive."""
    i, r = pair
    if mass <= 0 or mass % r:
        return
    m, c, b = mass//r, f.c, f.B[i]
    limit = isqrt((m*m*b*b-1)//c)
    x, z = primitive(f, i)
    for y in range(-limit, limit+1):
        real = x*b*m+c*z*y
        imag = z*b*m+x*y
        if real % (2*b) or imag % (2*b):
            continue
        a, h = real//(2*b), imag//(2*b)
        if (a-h*c) % 2 == 0:
            assert a > 0 and a*a > c*h*h
            yield a, h


def assignments(f, k, pairs, static, mass):
    if not static and not pairs:
        if mass == 0:
            yield (), ()
        return
    if static:
        g = static[0]
        cost = k//g
        for val in range(1, mass//cost+1):
            for ps, rs in assignments(f, k, pairs, static[1:], mass-val*cost):
                if rs and rs[0][0] == g and rs[0][1] < val:
                    continue
                yield ps, ((g, val),)+rs
        return
    i, r = pairs[-1]
    choices = (mass,) if len(pairs) == 1 else range(r, mass, r)
    for part in choices:
        for val in values(f, (i, r), part):
            for ps, rs in assignments(f, k, pairs[:-1], (), mass-part):
                yield ps+((i, r, val),), rs


def power_moments(f, k, ps, rs):
    """Integer unit coefficients of V^a (V^sigma)^b W^h."""
    c = f.c

    # Test tau(V-V^sigma) first. Its static summands vanish.
    if sum(r*(c//f.B[i])*primitive(f,i)[1]*val[1] for i,r,val in ps) % k:
        return None

    def powers(x):
        x2 = multiply(c, x, x)
        return (2, 0), x, x2, multiply(c, x, x2)

    data = [(r, conj(primitive(f, i)), f.B[i], powers(val), powers(unit(f, i)))
            for i, r, val in ps]
    tests = [(1, 0, 1), (0, 1, 0), (2, 0, 0), (1, 1, 0)]
    values = {}
    for a, b, h in tests+list(product(range(4), repeat=3)):
        numerator = 0
        for r, p, norm, vs, ws in data:
            u = multiply(c, vs[a], conj(vs[b]))
            v = multiply(c, p, ws[h])
            t = r*multiply(c, u, v)[0]
            assert t % norm == 0
            numerator += t//norm
        numerator += sum((k//g)*val**(a+b) for g, val in rs)
        if numerator % k:
            return None
        values[a, b, h] = numerator//k
    # V and W V^sigma are the two actual Perron columns.
    return tuple(values[t] for t in ((2, 0, 0), (0, 2, 2), (3, 0, 0), (0, 3, 3)))


@cache
def induction_values(f, base, signed):
    n, e, q, k = base
    pairs, static = signed
    a = q*q*f.B[e]//f.B[n]
    alpha = (isqrt(a*(f.T[n-e]+2)), -isqrt(a*(f.T[n-e]-2)//f.c))
    assert alpha[0]**2-f.c*alpha[1]**2 == 4*a

    def choices():
        yield pairs[1:], static
        for g, count in Counter(static).items():
            if count >= 2 and g >= f.c and 2*g % f.c == 0:
                rest = list(static)
                rest.remove(g)
                rest.remove(g)
                yield pairs[1:]+((0, k//g),), tuple(rest)

    found = []
    for extra, gs in choices():
        for ps, rs in assignments(f, k, extra, gs, k-q*f.C[n]):
            full = ((e, 1, alpha),)+ps
            if power_moments(f, k, full, rs):
                found.append((full, rs))
    return tuple(found)


def lift_tests(f, base, signed, ordinary):
    """Compare the second and third powers of the same two objects in R,T."""
    k = base[3]
    pairs, gs = ordinary
    assert all(gs.count(g) <= 2 for g in gs)
    assert all(g < f.c or 2*g % f.c for g in gs if gs.count(g) == 2)
    R = []
    for ps, rs in assignments(f, k, pairs, gs, k):
        val = power_moments(f, k, ps, rs)
        if val:
            R.append(val)
    T = [power_moments(f, k, ps, rs) for ps, rs in induction_values(f, base, signed)]
    matches = list(product(R, T))
    stats = [len(T), len(R)]
    for i, d in ((0, 4), (2, 2)):
        matches = [(r, t) for r, t in matches
                   if all(r[j] >= abs(t[j]) and (r[j]-t[j]) % d == 0
                          for j in (i, i+1))]
        stats.append(len(matches))
    return tuple(stats)


def finish(data):
    tail = []
    rows = []
    def supplement(spectrum):
        pairs, static = spectrum
        return ','.join([f'[{i},{r}]' for i,r in pairs[1:]]+list(map(str,static)))
    for f, base, signed, ordinary in data:
        if not induction_values(f, base, signed):
            continue
        c, k = f.c, base[3]
        tail.append((c, base, signed, ordinary))
        stats = ('-',)*4
        if c == 5:
            # The two sums at the residue of u^2 differ. See the paper.
            assert (base, signed, ordinary) == (
                (6, 0, 1, 120), (((0, 1), (1, 60), (4, 4)), (4,)),
                (((6, 1), (2, 12), (2, 12)), (4,)))
        else:
            stats = lift_tests(f, base, signed, ordinary)
            print("Signed, ordinary, after squares, after cubes", stats)
            if c == 8:
                assert base == (4, 0, 1, 112)
                assert ordinary == (((4, 1), (1, 4)), (4, 4, 8))
                if len(signed[1]) == 3:
                    assert stats == (2, 18, 2, 0)
                else:
                    assert signed == (((0, 1), (2, 7), (3, 4)), (4,))
                    assert stats == (6, 18, 6, 4)
                    # The two four-rows are in one block. The resulting
                    # involution cannot have signed negative mass one half.
                    assert all((14+a*17+b*4+c0*7) % 8
                               for a, b, c0 in product((0, 1), repeat=3))
                    assert all(a+b*21+c0*20+d*14 != 28
                               for a, b, c0, d in product((0, 1), repeat=4))
            else:
                assert c == 12 and base == (6, 2, 1, 240)
                assert stats == ((1, 20, 2, 0) if len(ordinary[0]) == 2 else (1, 4, 0, 0))
        n,e,q,k=base
        assert q==1
        rows.append('&'.join(map(str,(c,n,e,k,supplement(ordinary),supplement(signed),*stats))))
    for row in sorted(rows):
        print(row)
    # Compare each spectrum with its own assignment and lift counts.
    from pathlib import Path
    paper=Path(__file__).resolve().parents[1]/'uniform_quadratic.tex'
    printed=[line.strip().replace(' ','').removesuffix(r'\\') for line in paper.read_text().splitlines()
             if line.count('&')==9 and line.strip()[0].isdigit()]
    assert sorted(rows)==sorted(printed)
    assert Counter(row[0] for row in tail) == {5: 1, 8: 2, 12: 3}
    print("Quadratic descent. No nonspherical pair of orders.")


if __name__ == "__main__":
    finish(spectra())

