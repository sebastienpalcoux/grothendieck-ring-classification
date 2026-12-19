"""Integral character rows, for the two-transposition and perfect cases.

The search uses residual reciprocal mass. Its inputs are ranks,
congruences, orbit weights and the exclusions in the two proofs.
There is no upper cutoff on dimensions or fusion coefficients.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import isqrt, lcm, prod


@lru_cache(maxsize=8192)
def factors(n):
    assert n > 0
    p, out = 2, []
    while p*p <= n:
        if n % p == 0:
            v = 0
            while n % p == 0:
                n //= p
                v += 1
            out.append((p, v))
        p = 3 if p == 2 else p + 2
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def divisors(n):
    div = [1]
    for p, v in factors(n):
        div = [a*p**b for a in div for b in range(v+1)]
    return sorted(div)


def lists(length, total, floor, modulus, minimum, fives=1, sevens=2):
    """Increasing codes y in r remaining positions, followed by D > y."""
    def fill(codes, x, small, multiple):
        r = length - len(codes)
        a, c = x.numerator, x.denominator

        def allowed(y):
            return ((y != 5 or codes.count(5) < fives)
                    and (y != 7 or codes.count(7) < sevens))

        if r == 1:
            # a/c = 1/y + 1/D, D/y = c/j an integer >= 2.
            for j in divisors(c):
                if j == c:
                    continue
                y, rem = divmod(c+j, a)
                if rem or y < small or not allowed(y):
                    continue
                dim = c//j * y
                if dim >= minimum and dim % multiple == 0:
                    yield dim, codes + (y,)
            return
        lower = max(small, c//a+1)
        upper = (2*r+1)*c//(2*a)
        if a*minimum > c:
            upper = min(upper, r*c*minimum//(a*minimum-c))
        for y in range(lower, upper+1):
            if allowed(y):
                yield from fill(codes+(y,), x-Fraction(1, y), y, lcm(multiple, y))

    yield from fill((), total, floor, modulus)


def common(dim, codes):
    """Tests common to both sections."""
    count = Counter(codes)
    if any(p in count and dim % (p*p) == 0 for p in (5, 7)):
        return False
    # No prime-power dimension among nontrivial induction objects.
    if any(len(factors(dim//f)) < 2 for f in count):
        return False
    for p, v in factors(dim):
        if v == 1:
            if not any(f % p == 0 and (1 + e*(dim//f)) % p == 0
                       for f, m in count.items() for e in range(1, m+1)):
                return False
        # A non-square contribution needs a repeated codegree
        # divisible by p, apart from the rational fours.
        exponent = v
        for f in codes:
            while f % p == 0:
                f //= p
                exponent += 1
        if exponent % 2 and not any(f != 4 and m > 1 and f % p == 0
                                    for f, m in count.items()):
            return False
    return True


def possible_blocks(dim, codes):
    """Dyadic partitions in the perfect case."""
    def partition(seq):
        if not seq:
            return True
        for size in range(2, len(seq)+1):
            for part in combinations(range(1, len(seq)), size-1):
                block = (seq[0],) + tuple(seq[i] for i in part)
                if 4 in block:
                    if block.count(4) > 1 or any(x % 4 for x in block):
                        continue
                    if size == 2 and (block[1] < 28 or block[1] % 16 != 12):
                        continue
                if sum(Fraction(1, x) for x in block).denominator % 2 == 0:
                    continue
                if dim in block and dim >= 7*lcm(*block[:-1])**2:
                    continue
                if partition(tuple(y for i, y in enumerate(seq) if i and i not in part)):
                    return True
        return False

    return partition(tuple(x for x in codes+(dim,) if x % 2 == 0))


def missing(dim, codes):
    """Possible codegrees of the omitted row in the absence of a lift."""
    ds = {x for x in divisors(dim//4) if len(factors(x)) >= 2}
    return {f for f in codes if f % 4 == 0
            and any(1 + dim//f - x in ds for x in ds)}


def positive(weights, height, low=1):
    """K, sorted among successive coordinates of the same weight."""
    if not weights:
        if height == 0:
            yield ()
        return
    w = weights[0]
    for x in range(low, isqrt(height//w)+1):
        start = x if weights[1:2] == (w,) else 1
        for rest in positive(weights[1:], height-w*x*x, start):
            yield (x,) + rest


@lru_cache(maxsize=4096)
def signed_rows(weights, height):
    if not weights:
        return [()] if height == 0 else []
    w = weights[0]
    radius = isqrt(height//w)
    return [(x,)+rest for x in range(-radius, radius+1)
            for rest in signed_rows(weights[1:], height-w*x*x)]


def dot(v, w):
    return sum(a*b for a, b in zip(v, w)) + v[-1]*w[-1]


def complete(dim, codes, scale, vector, lifted):
    """Build sums of positive rows over equal codes, then recover d."""
    last = codes[-1]
    m = Counter(codes[:-1])
    order = sorted(m, key=lambda f: m[f]*(f-2*m[f]))
    weights = (1, 1, 1, 1, 2)

    def fill(rows):
        if len(rows) == len(order):
            degree = []
            for j in range(5):
                num = (dim//last * scale * vector[j]
                       - sum(dim//f * v[j] for f, v in zip(order, rows)))
                x, rem = divmod(num, 1+dim//last)
                if rem or x < 3 or x % 2 != int(j == 4):
                    return
                degree.append(x)
            if dot(degree, degree) == dim-2:
                yield (tuple(degree), tuple(rows))
            return
        f = order[len(rows)]
        n = m[f]
        for v in signed_rows(weights, n*(f-2*n)):
            if not lifted and n == 1 and f in (5, 6, 8) and abs(v[-1]) != 1:
                continue
            if dot(v, vector):
                continue
            if any(dot(v, w) != -2*n*m[g] for w, g in zip(rows, order)):
                continue
            # Within each equality class of earlier columns the new
            # entries can be put in increasing order.
            if any(vector[j] == vector[j+1] and v[j] > v[j+1]
                   and all(w[j] == w[j+1] for w in rows) for j in range(3)):
                continue
            yield from fill(rows+[v])

    yield from fill([])


def integral_profiles(case):
    perfect = case == 'perfect'
    lifted = case == 'lift'
    if perfect:
        data = lists(7, Fraction(1), 4, 2, 5400)
    elif lifted:
        data = lists(5, Fraction(1, 2), 6, 4, 10800, sevens=1)
    else:
        data = lists(5, Fraction(1, 2), 5, 4, 5400)

    count = Counter()
    out = []
    for dim, codes in data:
        count['lists'] += 1
        if not common(dim, codes):
            continue
        count['common'] += 1
        if perfect:
            if not possible_blocks(dim, codes):
                continue
        elif not lifted:
            omit = missing(dim, codes)
            if not omit or codes[:3] == (5, 6, 8):
                continue
        count['local'] += 1
        assert codes[-1] > codes[-2]
        scale = dim // lcm(1 if perfect else 2, *codes[:-1])
        height, rem = divmod(dim+codes[-1], scale**2)
        if rem:
            continue
        if perfect:
            if next(positive((1,)*7, height), None):
                out.append((dim, codes, height))
            continue
        for k in positive((1, 1, 1, 1, 2), height):
            if not lifted:
                if codes[0] == 5 and 2*k[-1] not in k[:-1]:
                    continue
                if omit == {codes[-1]} and scale % 2 and any(x % 2 for x in k):
                    continue
            count['vectors'] += 1
            for degree, sums in complete(dim, codes, scale, k, lifted):
                out.append((dim, codes, k, degree, sums))
    print('Integral', case, dict(count), 'survivors', len(out))
    for candidate in out:
        print(' ', candidate)
    return out


def run():
    assert integral_profiles('no lift') == []
    lift = integral_profiles('lift')
    assert {d for d, *_ in lift} == {16536, 19740}
    assert len(lift) == 3
    assert integral_profiles('perfect') == [
        (73920, (4, 5, 6, 6, 8, 11, 1344), 24),
        (26520, (4, 5, 6, 6, 8, 13, 68), 92)]


if __name__ == "__main__":
    run()
