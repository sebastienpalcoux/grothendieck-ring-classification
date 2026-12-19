"""One moving pair in quadratic degree: arithmetic on the static rows.

Characters are described by (formal codegree, signed discriminant), using 1
for a single rational row. The lists of fields below are used after bounds
on the repeated lengths, as explained in the manuscript.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement as reps, product
from math import gcd, isqrt, lcm, prod

from puquadratic import sf


def valuation(n, p):
    assert n > 0
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return e


def primes(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def fundamental_signed(d):
    if d % 4 == 1:
        return sf(abs(d)) == abs(d)
    return d % 16 in (8, 12) and sf(abs(d)//4) == abs(d)//4


def orbits(lengths, c):
    """Rational axes and quadratic pairs. Apply the antisymmetric determinant."""
    choices = []
    for f in sorted(set(lengths)):
        m = lengths.count(f)
        # Higher orbits excluded in the text for these multiplicities.
        assert m <= 2 or (f == 6 and m <= 5) or (f == 8 and 3 <= m <= 4)
        if m == 1:
            choices.append([((f, 1),)])
            continue
        ds = [d for d in range(-f, f+1) if abs(d) >= 3 and fundamental_signed(d)
              and 2*f % d == 0 and (d > 0 or f % d == 0)]
        choices.append([tuple(sorted(((f, 1),)*(m-2*i)+tuple((f, d) for d in z)))
                        for i in range(m//2+1) for z in reps(ds, i)])
    for blocks in product(*choices):
        w = sum(blocks, ())
        if lengths.count(5) == 2 and ((5, 5) in w) != (c % 5 == 0):
            continue
        if sf(prod(f//-d for f, d in w if d < 0)) == 1:
            yield w


def match(V, p):
    """Pair factors with opposite leading weights and compatible residues."""
    if not V:
        return True
    x, j = V[0]
    for i, (y, k) in enumerate(V[1:], 1):
        if (x+y) % p or {j, k} == {1, 2}:
            continue
        if match(V[1:i]+V[i+1:], p):
            return True
    return False


def odd_test(c, w, p, C=1, e=0):
    """At an odd p dividing a static length. Optional extra length k in
    square class C with v_p(k)=e. Try every possible square unit.
    A flag of 1 requires rational residue, 2 nonrational, 0 either.
    """
    assert p > 2
    height = max([e]+[valuation(f, p) for f, _ in w])
    if not height:
        return True
    lead = 0
    fixed = []
    for f, d in w:
        v = valuation(f, p)
        if v == height:
            lead += (1+(d != 1))*pow(f//p**v, -1, p)
        if v != 1:
            continue
        x = pow(f//p, -1, p)
        if d == 1:
            fixed.append((x, 1))
        elif d % p == 0:
            fixed.append((2*x, 1))
        else:
            fixed.extend([(x, 2 if pow(d, (p-1)//2, p) != 1 else 0)]*2)
    units = (1,)
    if e in (1, height):
        t = C//p**valuation(C, p)
        units = {t*i*i % p for i in range(1, p)}
    for k in units:
        total = (lead+(pow(k, -1, p) if e == height else 0)) % p
        if not total:
            continue
        entries = fixed.copy()
        if e == 1:
            entries.append((pow(k, -1, p), 1))
        if height == 1:
            if c % p == 0:
                entries.append((-total, 1))
            else:
                flag = 1 if pow(c, (p-1)//2, p) == 1 else 2
                entries.extend([(-total*pow(2, -1, p), flag)]*2)
        if match(entries, p):
            return True
    return False


def pair(x, y):
    return sum(i*j for i, j in zip(x, y))


def solve(rows, first=0):
    """Pivot columns as linear functions of the free columns and a constant.
    All eight coordinates are present in the input, only seven are variables.
    """
    m = [list(u[1:])+[-u[0]*first] for u in rows]
    piv = []
    for j in range(7):
        g = len(piv)
        i = next((i for i in range(g, len(m)) if m[i][j]), None)
        if i is None:
            continue
        m[g], m[i] = m[i], m[g]
        u = m[g]
        for i, r in enumerate(m):
            if i == g or not r[j]:
                continue
            x = tuple(t*u[j]-y*r[j] for t, y in zip(r, u))
            d = gcd(*x)
            m[i] = [a//d for a in x]
        piv.append(j)
    assert len(piv) == len(rows)
    free = tuple(i for i in range(7) if i not in piv)
    M = lcm(*(a[j] for a, j in zip(m, piv)))
    E = tuple(tuple(-a[i]*(M//a[j]) for i in free)+(a[-1]*(M//a[j]),)
              for a, j in zip(m, piv))
    return tuple(piv), free, M, E


def extend(rows, first, squared, marks=()):
    """Orthogonal integral rows up to signed permutations of nonunit columns."""
    piv, free, M, E = solve(rows, first)
    N = squared-first*first
    if N < 0:
        return
    if not rows:
        def sub(k, u, low, t):
            if k == 0:
                if u == 0:
                    yield (first,)+t
                return
            for j in range(low, isqrt(u//k)+1):
                yield from sub(k-1, u-j*j, j, t+(j,))
        yield from sub(7, N, 0, ())
        return
    w = isqrt(N)
    seen = set()
    d = [a[-2] for a in E]
    B = M*M+pair(d, d)
    for z in product(range(-w, w+1), repeat=len(free)-1):
        u = N-pair(z, z)
        if u < 0:
            continue
        h = tuple(a[-1]+pair(a, z) for a in E)
        dot = pair(h, d)
        disc = dot*dot+B*(u*M*M-pair(h, h))
        if disc < 0 or isqrt(disc)**2 != disc:
            continue
        for v in sorted({isqrt(disc), -isqrt(disc)}):
            q, b = divmod(v-dot, B)
            if b:
                continue
            w0 = tuple(i+q*j for i, j in zip(h, d))
            if any(i % M for i in w0):
                continue
            y = [0]*7
            for j, x in zip(piv, w0):
                y[j] = x//M
            for j, x in zip(free, z+(q,)):
                y[j] = x
            Y = (first,)+tuple(y)
            key = tuple(sorted(max(t, tuple(-x for x in t))
                               for t in list(zip(*(rows+marks+(Y,))))[1:]))
            if key not in seen:
                seen.add(key)
                yield Y


@cache
def frame(w):
    if not w:
        return [()]
    f, d = w[-1]
    out = []
    for t in frame(w[:-1]):
        if d == 1:
            out.extend(t+(x,) for x in extend(t, 1, f))
            continue
        a = 1 if d % 4 == 0 else 2
        for z in extend(t, 0, 2*f//abs(d)):
            for x in extend(t+(z,), a, f*a*a//2):
                if a == 2 and any((i-j) % 2 for i, j in zip(x, z)):
                    continue
                out.append(t+(x, z))
    return out


def usable(F):
    """No coordinate vanishes on all differences with unit coordinate zero."""
    _, _, _, E = solve(F)
    return all(any(a[:-1]) for a in E)


@cache
def indicators(w):
    """Frames grouped by the mean indicator evaluation at each length."""
    out = {}
    for F in frame(w):
        if not usable(F):
            continue
        j = 0
        traces = []
        neg = []
        for f, d in w:
            h = 2 if d != 1 and d % 4 == 0 else 1
            traces.append(tuple(x*h for x in F[j]))
            if d < 0:
                neg.append(F[j+1])
            j += 1+(d != 1)
        S = {i for y in neg for i, z in enumerate(y) if z}
        if len(S) != 2*len(neg):
            continue
        if S:
            invol = [[int(i == j)-2*sum(Q(u[i]*u[j], pair(u, u)) for u in neg)
                      for i in S] for j in S]
            if any(max(map(abs, u)) != 1 for u in invol):
                continue
        for e in product(*[(0,) if j in S else (-1, 1) for j in range(1, 8)]):
            values = []
            means = {}
            lengths = [f for f, d in w for _ in range(1+(d != 1))]
            for (f, d), u in zip(w, traces):
                x = pair((1,)+e, u)
                if (f % 2 and x != 1+(d != 1)) or (f == 4 and x not in (0, 2)):
                    break
                means[f] = means.get(f, 0)+x
                values.append(x)
            else:
                key = tuple(Q(means[f], lengths.count(f)) for f in lengths)
                out.setdefault(key, []).append((F, tuple(values)))
    return out


def blocks(w, F, values):
    """Even static characters grouped by dyadic reduction up to Frobenius."""
    j = 0
    E = {}
    for (f, d), z in zip(w, values):
        if f % 2 == 0:
            if d % 2 and d != 1:
                assert d % 8 == 5
                pi = tuple(((x-y)//2 % 2, y % 2) for x, y in zip(F[j], F[j+1]))
                # Frobenius on (1+sqrt(d))/2 adds 1 in the inert case.
                pf = tuple(((x+y) % 2, y) for x, y in pi)
            else:
                b = 0 if d == 1 else d//4 % 2
                pi = pf = tuple(((x+b*y) % 2, 0) for x, y in
                                zip(F[j], F[j] if d == 1 else F[j+1]))
            r = min(pi, pf)
            k = 1+(d != 1)
            if r not in E:
                E[r] = [[], 0, 0]
            E[r][0].extend([f]*k)
            E[r][1] += Q(k, f)
            E[r][2] += Q(z-k, f)
        j += 1+(d != 1)
    return list(E.values())
