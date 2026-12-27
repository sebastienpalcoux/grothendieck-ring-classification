"""Small fusion rules and operations used to construct the introductory list.

R[i][j][k] is the coefficient of k in i times j. The unit is 0.
An index repeated in a sum is included with its multiplicity.
All computations are over the integers or rational numbers.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product


def integer(x):
    assert int(x) == x
    return int(x)


def table(n, coeff):
    return [[[integer(coeff(i, j, k)) for k in range(n)]
             for j in range(n)] for i in range(n)]


def sums(n, terms):
    def make(i, j):
        v = Counter(terms(i, j))
        assert v and all(0 <= k < n for k in v), (n, i, j, v)
        return [v[k] for k in range(n)]
    return [[make(i, j) for j in range(n)] for i in range(n)]


def summands(R, i, j):
    return [k for k, m in enumerate(R[i][j]) for _ in range(m)]


def dual(R):
    return [next(j for j in range(len(R)) if row[j][0]) for row in R]


def tensor(R, S):
    n = len(S)
    return table(len(R)*n, lambda i, j, k:
                 R[i//n][j//n][k//n]*S[i % n][j % n][k % n])


def mm(M, N):
    return [[sum(a*b for a, b in zip(x, y)) for y in zip(*N)] for x in M]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def lin(a, M, b, N):
    return [[a*x+b*y for x, y in zip(v, w)] for v, w in zip(M, N)]


def minus(M, N):
    return lin(1, M, -1, N)


def regular(R, perm=None, t2=0):
    """Basis X_i, X_i t with the given conjugation and t^2."""
    n = len(R)
    if perm is None:
        perm = range(n)

    def terms(i, j):
        a, x = divmod(i, n)
        b, y = divmod(j, n)
        v = summands(R, x, perm[y] if a else y)
        if a and b:
            return [w for z in v for w in summands(R, z, t2)]
        return [z+(a+b)*n for z in v]
    return sums(2*n, terms)


def outside(R, left, star=None, right=None, triples=None):
    """Bimodule action and the exterior-to-exterior part of odd products.

    left[b][i][j] = [b i : j]. The coefficient [i j : b] is
    [b j* : i]. The default right action equals the left.
    """
    n, r = len(R), len(left[0])
    if star is None:
        star = range(r)
    if right is None:
        right = left

    def coeff(i, j, k):
        if i < n and j < n:
            return R[i][j][k] if k < n else 0
        if i < n:
            return left[i][j-n][k-n] if k >= n else 0
        if j < n:
            return right[j][i-n][k-n] if k >= n else 0
        if k < n:
            return left[k][star[j-n]][i-n]
        return triples(i-n, j-n, k-n) if triples else 0
    return table(n+r, coeff)


def singleton(R, dims, level=0):
    return outside(R, [[[d]] for d in dims], triples=lambda *a: level)


def cyclic(n):
    return sums(n, lambda i, j: [(i+j) % n])


def near(n, m):
    return singleton(cyclic(n), [1]*n, m)


def abelian(shape):
    R = cyclic(1)
    for n in shape:
        R = tensor(R, cyclic(n))
    return R


def multiple(R, dims, r, level=0, sign=1):
    """The line group C_r acts regularly on an additional r-tuple.

    Every nonline in R has dimension a multiple of r and acts by a
    scalar multiple of the all-ones matrix.
    """
    def act(e):
        return [[[(i+e*b) % r == j if b < r else integer(Q(d, r))
                  for j in range(r)] for i in range(r)]
                for b, d in enumerate(dims)]
    return outside(R, act(1), [(-sign*i) % r for i in range(r)],
                   act(sign), lambda *a: level)


def orbits(values, actions):
    unseen = set(values)
    sets = []
    while unseen:
        x = min(unseen)
        w = {x}
        while True:
            v = {f(y) for y in w for f in actions}
            if v <= w:
                break
            w.update(v)
        unseen.difference_update(w)
        sets.append(sorted(w))
    return sets


def frobenius(H, dims, shape, actions):
    """Hat(B) semidirect H, with H acting freely on B minus zero."""
    V = orbits(product(*(range(n) for n in shape)), actions)
    assert len(V[0]) == 1
    V = V[1:]
    n = len(V)
    d = sum(e*e for e in dims)
    assert all(len(w) == d for w in V)
    left = [[[e*int(i == j) for j in range(n)] for i in range(n)]
            for e in dims]
    slot = {x: i for i, v in enumerate(V) for x in v}
    star = [slot[tuple(-x % m for x, m in zip(v[0], shape))] for v in V]

    def triples(i, j, k):
        return sum(tuple((s+t) % m for s, t, m in zip(x, y, shape)) == V[k][0]
                   for x in V[i] for y in V[j])
    return outside(H, left, star, triples=triples)


def cyclic_action(p, k, a):
    assert pow(a, k, p) == 1
    return frobenius(cyclic(k), [1]*k, [p], [lambda x: (x[0]*a % p,)])


def dihedral(m, quaternion=False):
    """Representation ring of D_(2m), or Dic_(m/2) for even m."""
    if m % 2:
        return cyclic_action(m, 2, -1)
    h = m//2
    lines = cyclic(4) if quaternion and h % 2 else abelian([2, 2])

    def orbit(t):
        t = min(t % m, -t % m)
        if t == 0:
            return [0, 2]
        if t == h:
            return [1, 3]
        return [3+t]

    def terms(i, j):
        if i < 4 and j < 4:
            return summands(lines, i, j)
        if i < 4 or j < 4:
            i, j = min(i, j), max(i, j)
            return orbit(j-3+(i % 2)*h)
        return orbit(i+j-6)+orbit(i-j)
    return sums(h+3, terms)


def from_characters(rows, pairs=()):
    """Character inversion with rational rows and quadratic pairs.

    A quadratic pair is (f, d, a, b), i.e. the two rows
    (a +/- b sqrt(d))/2 of common length f.
    """
    def coeff(i, j, k):
        v = sum(Q(x[i]*x[j]*x[k], sum(t*t for t in x)) for x in rows)
        for f, d, a, b in pairs:
            s = 1 if d > 0 else -1
            v += Q(a[i]*a[j]*a[k]+d*(b[i]*b[j]*a[k]+s*b[k]*
                                     (a[i]*b[j]+b[i]*a[j])), 4*f)
        return v
    return table(len(rows[0]), coeff)


def rep_s4():
    return from_characters([[1, 1, 2, 3, 3], [1, 1, 2, -1, -1],
                            [1, 1, -1, 0, 0], [1, -1, 0, 1, -1],
                            [1, -1, 0, -1, 1]])


def rep_a5():
    return from_characters([[1, 3, 3, 4, 5], [1, -1, -1, 0, 1],
                            [1, 0, 0, 1, -1]],
                           [(5, 5, [2, 1, 1, -2, 0], [0, 1, -1, 0, 0])])


def rep_l11():
    return from_characters([
        [1, 5, 5, 10, 10, 11, 12, 12], [1, 1, 1, -2, 2, -1, 0, 0],
        [1, -1, -1, 1, 1, -1, 0, 0], [1, 1, 1, 1, -1, -1, 0, 0]],
        [(5, 5, [2, 0, 0, 0, 0, 2, -1, -1], [0]*6+[1, -1]),
         (11, -11, [2, -1, -1, -2, -2, 0, 2, 2], [0, 1, -1]+[0]*5)])


def perfect_660():
    return from_characters([
        [1, 3, 3, 4, 5, 10, 10, 20], [1, 3, 3, 4, 5, -1, -1, -2],
        [1, 0, 0, 1, -1, 1, 1, -1], [1, 0, 0, 1, -1, -1, -1, 1],
        [1, -1, -1, 0, 1, 1, -1, 0], [1, -1, -1, 0, 1, -2, 2, 0]],
        [(5, 5, [2, 1, 1, -2, 0, 0, 0, 0], [0, 1, -1]+[0]*5)])


def two_transpositions(big):
    """The two systems of five positive rows of Proposition threetrans."""
    if big:
        base = [(10, 16, 9, 10), (0, 1, -1, 0), (-2, 0, 1, 0),
                (1, -2, 0, 1), (2, 0, 1, -2)]
    else:
        base = [(2, 8, 3, 4), (-1, 1, 0, -1), (-1, -1, 0, 1),
                (2, 0, -1, 0), (2, -2, 3, -1)]
    rows = [(1, 1, x, y, z, z, w, w) for x, y, z, w in base]
    # The three negative rows come from the signed order on 1,P,Q.
    rows.append((1, -1, 0, 0, -1, 1, 0, 0))
    if not big:
        return from_characters(rows+[(1, -1, 0, 0, 1, -1, q, -q)
                                     for q in (2, -1)])
    return from_characters(rows, [(8, -2, [2, -2, 0, 0, 2, -2, 0, 0],
                                   [0]*6+[2, -2])])


def paired(R, swap):
    """Two exterior objects. swap specifies the exchanging lines.

    The other neutral labels act by the all-ones matrix.
    """
    lines = [sum(row) == 1 for row in (R[i][dual(R)[i]]
                                      for i in range(len(R)))]
    left = [([[0, 1], [1, 0]] if i in swap else eye(2)) if u
            else [[1, 1], [1, 1]] for i, u in enumerate(lines)]
    return (outside(R, left, perm) for perm in ([0, 1], [1, 0]))


def integral_models():
    for name, R in [
            ("C8", cyclic(8)), ("C4C2", abelian([4, 2])),
            ("C2cubed", abelian([2]*3)),
            ("D8", regular(cyclic(4), [0, 3, 2, 1])),
            ("Q8", regular(cyclic(4), [0, 3, 2, 1], 2))]:
        yield name, R

    for f in range(2):
        for t in range(2):
            yield "D10e%d%d" % (f, t), regular(
                dihedral(5), [0, 1, 3, 2] if f else None, t)
        yield "A4e%d" % f, regular(near(3, 2), [0, 2, 1, 3] if f else None)
    yield "Hopf32", singleton(dihedral(8), [1]*4+[2]*3)
    for tag, S in (("cy", (9,)), ("el", (3, 3))):
        R = frobenius(cyclic(2), [1, 1], S,
                      [lambda x: tuple(-a % m for a, m in zip(x, S))])
        for j, T in enumerate(paired(R, [1])):
            yield "TY9%s%d" % (tag, j), T
    P = [[0, 0, 1], [0, 0, 1], [1, 1, 1]]
    B = [[1, 0, 1], [0, 1, 1], [1, 1, 2]]
    g = [1, 0, 2]
    M = [eye(3), [eye(3)[i] for i in g], P, B, [B[i] for i in g]]
    for j, star in enumerate(([0, 1, 2], g)):
        yield "TY48%d" % j, outside(rep_s4(), M, star)

    yield "AGL8", near(7, 6)
    for sign, tag, m in ((-1, "GL32", 10), (1, "aff600", 23)):
        R = multiple(near(3, 2), [1, 1, 1, 3], 3, sign=sign)
        yield tag, singleton(R, [1, 1, 1, 3, 2, 2, 2], m)
    for sign, tag in [(-1, "L7dual"), (1, "AGamma8")]:
        yield tag, multiple(cyclic_action(7, 3, 2), [1, 1, 1, 3, 3], 3, 2, sign)
    yield "D26", dihedral(13)
    for m, l in [(2, 4), (4, 2)]:
        def turn(v):
            return tuple(w % m for a, b in zip(v[::2], v[1::2])
                         for w in (-b, a-b))
        yield "act48%d" % m, frobenius(cyclic(3), [1]*3, [m]*l, [turn])
    yield "act68", cyclic_action(17, 4, 4)
    yield "act80", frobenius(cyclic(5), [1]*5, [2]*4,
                             [lambda x: (x[3],)+tuple(a ^ x[3] for a in x[:3])])
    yield "act78", cyclic_action(13, 6, 4)

    def q8orbit(i, j):
        if min(i, j) < 6:
            if max(i, j) < 6:
                return [(i+j) % 6]
            return [6+(i+j) % 2]
        # In Q8 the two free orbits are inverse, so XY contains the
        # three characters over +1 and X^2 = Y^2 those over -1.
        return [(i+j+1) % 2+2*k for k in range(3)]+[6, 7]
    orbits = sums(8, q8orbit)
    assert dual(orbits)[6:] == [7, 6]
    assert summands(orbits, 6, 7) == [0, 2, 4, 6, 7]
    assert summands(orbits, 6, 6) == summands(orbits, 7, 7) == [1, 3, 5, 6, 7]
    yield "Q8equiv", orbits

    def matrix(a, b, c, d):
        return lambda v: ((a*v[0]+b*v[1]) % 5, (c*v[0]+d*v[1]) % 5)

    yield "Dic300", frobenius(dihedral(6, True), [1]*4+[2]*2, [5, 5],
                              [matrix(0, -1, 1, 1), matrix(2, 0, -2, -2)])
    yield "Q200", frobenius(singleton(abelian([2, 2]), [1]*4),
                            [1]*4+[2], [5, 5],
                            [matrix(2, 0, 0, -2), matrix(0, 1, -1, 0)])
    yield "S5dual", two_transpositions(False)
    yield "M10", two_transpositions(True)
    I, J = eye(3), [[1]*3 for _ in range(3)]
    for b in range(2):
        yield "triality%d" % b, outside(
            rep_s4(), [I, I, minus(J, I), J, J],
            triples=lambda i, j, k: (i+j+k) % 3 != b)
    yield "A6dual", outside(
        rep_a5(), [I, J, J, lin(1, I, 1, J), lin(2, J, -1, I)],
        triples=lambda i, j, k: 3-int((i+j+k) % 3 == 0))
    yield "L11dual", perfect_660()
    yield "L11", rep_l11()


def weak_models():
    for i, T in enumerate(paired(cyclic(6), [1, 3, 5])):
        yield "weakC6%d" % i, T
    yield "weakS3", next(paired(regular(cyclic(3), [0, 2, 1]), [3, 4, 5]))
    yield "TY7", near(7, 0)
    for i, T in enumerate(paired(tensor(cyclic(2), dihedral(3)), [1, 4])):
        yield "weak24%d" % i, T
    yield "weak42", multiple(cyclic_action(7, 3, 2), [1, 1, 1, 3, 3], 3,
                              sign=-1)


def quadratic(R, a, b):
    """Central X, X^2 = a + b X, with a and b given as sums."""
    n = len(R)

    def terms(i, j):
        v = summands(R, i % n, j % n)
        power = i//n+j//n
        if power < 2:
            return [k+power*n for k in v]
        return [k+n*t for z in v for t, L in enumerate([a, b]) for u in L
                for k in summands(R, z, u)]
    return sums(2*n, terms)


def P(k):
    return sums(k//2+1, lambda i, j: range(abs(i-j), min(i+j, k-i-j)+1))


fib = near(1, 1)
E = quadratic(fib, [0], [0, 1])
P6 = quadratic(cyclic(2), [0], [0, 1])
Sp = quadratic(cyclic(2), [1], [0, 1])
D2 = quadratic(cyclic(2), [0], [0, 1, 0, 1])


def haagerup():
    X = [[0, 1, 0, 0], [1, 0, 0, 1], [0, 0, 1, 1], [0, 1, 1, 1]]
    Z = minus(mm(X, X), eye(4))
    return [eye(4), X, minus(minus(mm(X, Z), X), Z), Z]


def e8():
    F = tensor(cyclic(2), fib)[1]
    p = [eye(4)[i][:2]+fib[1][i] for i in range(2)]
    p += [row+row for row in fib[1]]
    return outside(E, [eye(4), F, p, mm(F, p)])


def odd_near(m, a, sign):
    b, c = (2, 1) if a else (1, m//3)
    X = [[a, b, b, b]]+[[b, c, c, c]]*3

    def act(s):
        return [[eye(4)[i] for i in [0]+[1+(j+h*s) % 3 for j in range(3)]]
                for h in range(3)]+[X]
    return outside(near(3, m), act(1), [0]+[1+(-sign*j) % 3 for j in range(3)],
                   act(sign))


def charge():
    rules = {(1, 1): [0, 1, 2], (1, 2): [1, 2, 3, 4],
             (1, 3): [4, 2], (1, 4): [3, 2], (2, 2): [0, 1, 2, 2, 3, 4],
             (2, 3): [3, 1, 2], (2, 4): [4, 1, 2],
             (3, 3): [1, 4], (4, 4): [1, 3], (3, 4): [0, 2]}
    R = sums(5, lambda i, j: rules[min(i, j), max(i, j)] if i*j else [i+j])
    M = [[0, 1, 0], [1, 1, 1], [0, 1, 1]]
    M2 = mm(M, M)
    return outside(R, [eye(3), minus(M2, M), minus(M2, eye(3)), M, M])


def hecke_extension(k, l):
    # 1, e, f, ef, fe, efe. Columns of the reduction by a left letter.
    e = [[1], [0, 1], [3], [2, 3], [5], [4, 5]]
    f = [[2], [4], [0, 2], [5], [1, 4], [3, 5]]
    words = [[], [e], [f], [e, f], [f, e], [e, f, e]]

    def reduce(i, j):
        v = [j]
        for g in reversed(words[i]):
            v = [b for a in v for b in g[a]]
        return v
    R = sums(6, reduce)
    x = fib[1]
    xx = mm(x, x)
    odd = [[k, l], [l, k+l], [k+l, k+2*l]]
    return outside(R, [eye(2), x, x, xx, xx, mm(x, xx)],
                   triples=lambda i, j, h: odd[i+j][h])


def graded_irrational():
    for name, R in (("FibC4", cyclic(4)), ("FibV4", abelian([2, 2]))):
        yield name, tensor(fib, R)
    for f in range(2):
        yield "Fib2e%d" % f, regular(tensor(fib, fib), [0, 2, 1, 3] if f else None)
        for t in range(2):
            for name, R in (("P6", P6), ("Sp", Sp), ("2D2", D2)):
                if name == "2D2" and t != f:
                    continue
                yield "%se%d%d" % (name, f, t), regular(
                    R, [0, 1, 3, 2] if f else None, t)
        yield "C36e%d" % f, regular(near(3, 6), [0, 2, 1, 3] if f else None)
    yield "C33e", regular(near(3, 3))
    yield "P7e", regular(P(7))
    yield "H1e", regular(haagerup())
    yield "Ee", regular(E)
    yield "E8", e8()
    yield "C33odd", odd_near(3, 0, -1)
    for a, sign in product((0, 3), (1, -1)):
        yield "C36odd%d%s" % (a, "p" if sign == 1 else "m"), odd_near(6, a, sign)
    yield "charge", charge()
    yield "FibTY3", tensor(fib, near(3, 0))
    yield "Tgraded", hecke_extension(0, 0)


def four_orbit(klein, n, h):
    def add(i, j):
        return i ^ j if klein else (i+j) % 4

    def terms(i, j):
        if i < 4:
            return [add(i, j % 4)+4*(j//4)]
        x = add(i-4, j % 4 if klein else -j % 4)
        if j < 4:
            return [4+x]
        return [add(x, h)]+[4, 5, 6, 7]*n
    return sums(8, terms)


def twins(m, n):
    # 1,g,g^2,Y,P,Q_i. The mixed signs are fixed by inverting g.
    k, e = m//3, n//3
    L = [5, 6, 7]
    def terms(i, j):
        if i < 3:
            if j < 3:
                return [(i+j) % 3]
            return [j] if j < 5 else [5+(i+j-5) % 3]
        if j < 3:
            return [i] if i < 5 else [5+(i-j-5) % 3]
        if min(i, j) >= 5:
            return [(i-j) % 3]+[3]*k+[4]*e+L*(k*e)
        a, b = sorted([i, j])
        if a == b:
            return [0, 1, 2]+[a]*(m if a == 3 else n)
        if b < 5:
            return L
        return [7-a]+L*(k if a == 3 else e)
    return sums(8, terms)


def triple_equivariantization(R, perm, fixed):
    """Two fixed points 0,V. Three lifts each. Two free orbits.

    Only V can occur on a fixed nonline in the product of two such
    lifts, with coefficient one before choosing a lift. The self-dual
    lift squares to a sum containing that same lift.
    """
    assert R[fixed][fixed][fixed] == 1
    free = [o for o in orbits(range(8), [lambda i: perm[i]]) if len(o) == 3]
    forget = [[0]]*3+[[fixed]]*3+free

    def terms(i, j):
        if max(i, j) < 6:
            if min(i, j) < 3:
                return [3*(max(i, j)//3)+(i+j) % 3]
            v = [(i+j) % 3, 3+(i+j) % 3]
        else:
            v = []
        C = Counter(t for a in forget[i] for b in forget[j]
                    for t in summands(R, a, b))
        if max(i, j) >= 6:
            v += [z for z in range(6) for _ in
                  range(integer(Q(C[forget[z][0]], 3)))]
        return v+[6+k for k, w in enumerate(free) for _ in range(C[w[0]])]
    return sums(8, terms)


def common_line(h):
    # The copy on X commutes with the first one.
    B = P6 if h == 0 else Sp
    return quadratic(B, [h], [0, 1])


def h4():
    L = list(range(2, 8))*2
    # 1, g, a, ga, b, gb, bg, gbg
    words = [(0, 0, 0), (1, 0, 0), (0, 2, 0), (1, 2, 0),
             (0, 4, 0), (1, 4, 0), (0, 4, 1), (1, 4, 1)]

    def shift(i, p, q):
        if i < 4:
            return i ^ p ^ q
        return i ^ p ^ (2*q)

    def terms(i, j):
        p, x, a = words[i]
        b, y, q = words[j]
        m = a ^ b
        if not x:
            return [shift(y, p ^ m, q)]
        if not y:
            return [shift(x, p, q ^ m)]
        if x == 2:
            p ^= m
            v = L+([0] if y == 2 else [5])
        elif y == 2:
            q ^= m
            v = L+[6]
        else:
            v = L+([1, 2, 7] if m else [5, 6])
        return [shift(i, p, q) for i in v]
    return sums(8, terms)


def two_projected(name):
    # Positives are the symmetric triple coefficients of (q24sum).
    from itertools import combinations_with_replacement
    v = [6, 4, 4, 4, 3, 2, 2, 2, 2, 2]
    T = dict(zip(combinations_with_replacement(range(1, 4), 3), v))
    # Bases 1, Q, UQ, U or 1, I, IJ, J.
    bits = [(0, 0), (1, 0), (1, 1), (0, 1)]

    def neg(i, j, k):
        a, b = bits[i]
        c, d = bits[j]
        if name == "ex":
            if b*d and bits[k] == (a ^ c, 1):
                return 2*(-1)**(a*c)
            return (-1)**(a*c)*int(bits[k] == (a ^ c, b ^ d))
        e = int(name == "quat")
        return (-1)**(b*c+e*(a*c+b*d))*int(bits[k] == (a ^ c, b ^ d))

    def coeff(i, j, k):
        a, b, c = i % 4, j % 4, k % 4
        x, y, z = sorted([a, b, c])
        pos = T[x, y, z] if x else int(y == z)
        return Q(pos+(-1)**((i ^ j ^ k)//4)*neg(a, b, c), 2)
    return table(8, coeff)


def local_d14():
    def coeff(i, j, k):
        if max(i, j) < 6:
            v = range(abs(i-j), i+j+1)
            if k >= 6:
                return 6 in v
            return (k in v)+(12-k in v)
        if min(i, j) >= 6:
            if i == j:
                return k in [0, 2, 4, i]
            return k in [1, 3, 5]
        i, j = sorted([i, j])
        return coeff(j, k, i) if k >= 6 else coeff(i, k, j)
    return table(8, coeff)


def j6_or_7(n):
    # Representatives for lines, for P, for Pi, for X in that order.
    r = 2 if n == 6 else 1
    m = (n-r)//2
    h = r+r
    l = h+m
    R = list(range(r, 8))

    def line(z, i):
        if not z:
            return i
        if i < h or i >= l:
            return i ^ 1
        return h+(1-(i-h))

    def capital(i):
        t = min(i % n, -i % n)
        if not t or (n == 6 and t == 3):
            j = int(t != 0)
            return [j, j+r]
        return [h+t-1]

    def terms(i, j):
        i, j = min(i, j), max(i, j)
        if i < r:
            return [line(i, j)]
        if j < h:
            return [(i-r) ^ (j-r)]+R
        if i < h:
            a = line(i-r, j)
            return R+[a] if j < l else [b for b in R if b != a]
        if j < l:
            return R+capital(i+j-2*h+2)+capital(i-j)
        if i < l:
            return R
        if n == 6:
            return [line(i ^ j, x) for x in (0, 3, 4, 5, 6)]
        if i == j:
            return [0, 2, 3, 4, i, l+(i-l+1) % 3]
        return [1, 2, 3, 4, i if j == i+1 else j]
    return sums(8, terms)


def j8():
    # Invariant basis 1,U,V,W,Y,Z, last two are sums. Difference basis a,b.
    r = [1, 1, 2, 2, 3, 3, 4, 5]
    v = {(1, 1): [0]+r, (1, 2): [2]+r, (1, 3): [1, 1, 2, 2, 3, 4, 5],
         (1, 4): [4]+r, (1, 5): r[:-1],
         (2, 2): [0, 1, 4]+r, (2, 3): r, (2, 4): [2, 2]+r,
         (2, 5): r, (3, 3): [0, 1, 2, 2, 4, 3, 3],
         (3, 4): r, (3, 5): [1, 1, 2, 2, 4, 5],
         (4, 4): [0, 0, 1, 1]+r, (4, 5): r,
         (5, 5): [0, 0, 2, 2, 4, 3, 3, 5]}
    I = eye(2)
    J = [I[1], I[0]]
    M = [I, J, lin(-1, I, -1, J), minus(I, J), lin(1, I, 1, J), minus(J, I)]
    # Trilinear form on invariant and anti-invariant basis.
    def tr(i, j, k):
        if max(i, j, k) < 6:
            i, j, k = sorted([i, j, k])
            w = v[i, j] if i else [j]
            return w.count(k)*(1+(k >= 4))
        if sum(x >= 6 for x in (i, j, k)) != 2:
            return 0
        while i >= 6:
            i, j, k = j, k, i
        return M[i][j-6][k-6]*(2 if k == 6 else -2)

    def split(i):
        if i < 4:
            return [(i, Q(1))]
        return [(2+i//2, Q(1, 2)), (4+i//2, Q((-1)**i, 2))]

    def coeff(i, j, k):
        if k >= 6:
            k ^= 1
        return sum(a*b*c*tr(x, y, z) for (x, a), (y, b), (z, c) in
                   product(split(i), split(j), split(k)))
    return table(8, coeff)


def centralizer(n, cyclic_nine=False):
    from itertools import combinations_with_replacement
    # Labels in the order a_h, B_h, C_i, W_j of the centralizer theorem.
    order4 = n == 4
    m = 2 if order4 else 1
    c = 5 if order4 else 4
    copies = 8-c
    forget = [[0], [2], [0], [2], [1, 3]] if order4 else [[0], [0], [1, 4], [2, 3]]
    forget += [[]]*copies
    g = [1, 0, 3, 2, 4, 5, 7, 6]
    if order4:
        W = dict(zip(combinations_with_replacement(range(5, 8), 3),
                     map(int, "1110001111")))
    elif cyclic_nine:
        W = {(i, j, k): int(all((i-3+s*(j-3)+t*(k-3)) % 9
                                for s in (1, -1) for t in (1, -1)))
             for i, j, k in combinations_with_replacement(range(4, 8), 3)}
    else:
        # In F_3^2 the two remaining lines through the origin are the
        # sum and difference of any two distinct projective points.
        W = {(i, j, k): int(len({i, j, k}) == 2)
             for i, j, k in combinations_with_replacement(range(4, 8), 3)}

    def coeff(i, j, k):
        i, j, k = sorted((i, j, k))
        if i < m:
            return k == (g[j] if i else j)
        if i >= c:
            return W[i, j, k]
        # In the restriction of j*k, subtract the line at i-m if present.
        h = forget[i][0]
        u = sum((a+b) % n == h for a in forget[j] for b in forget[k])
        return 1+u-(i < 2*m and coeff(i-m, j, k))
    return table(8, coeff)


def extended_haagerup(index):
    """Recover the tensor from the frame in the extended Haagerup proof."""
    from itertools import combinations
    from math import isqrt
    x, y, s, pairs = {
        2: (1, 0, 3, [(-1, -1), (0, -1), (0, 1), (0, 1), (1, 0)]),
        3: (0, 1, 1, [(-1, 0), (-1, 0), (0, -1), (1, 0), (1, 1)]),
        4: (1, 1, 2, [(-1, 1), (0, -1), (0, 0), (0, 0), (1, 0)])
    }[index]
    v = [(1, -1, 0), (x, y, 0), (x, y, 0)]+[(a, b, 1) for a, b in pairs]
    star = [0, 2, 1, 3, 4, 5, 6, 7]
    I = range(8)
    lam = [((a*(1+s)+b*s+c*(s+s*s)+2) % 5)-2 for a, b, c in v]
    assert sum(t*t for t in lam) == 5
    t = [5*(i == 0)-a+b-lam[i] for i, (a, b, c) in enumerate(v)]

    def dot(W, V):
        return sum(a*b for a, b in zip(W, V))

    def mul(w, z):
        a, b, c = w
        d, e, f = z
        b, e = a+b+c, d+e+f
        p, q, u, h, l = a*d, a*e+b*d, c*d+b*e+a*f, b*f+c*e, c*f
        # r^3=r^2+4r+1, r^4=5r^2+5r+1.
        p, q, u = p+h+l, q+4*h+5*l, u+h+5*l
        return p, q-p-u, u

    G = [[5*(i == star[j])-dot(v[i], v[j])-lam[i]*lam[j]-Q(t[i]*t[j], 2)
          for j in I] for i in I]

    def det(r, c):
        a, b, u = r
        return sum(G[a][k]*(G[b][c[i-2]]*G[u][c[i-1]]-
                            G[b][c[i-1]]*G[u][c[i-2]]) for i, k in enumerate(c))
    J = next(j for j in combinations(I, 3) if det(j, j))
    T = -det(J, J)/2
    z = Q(isqrt(T.numerator), isqrt(T.denominator))
    assert z*z == T

    def coeff(i, j, k):
        k = star[k]
        h = dot(mul(v[i], v[j]), v[k])+lam[i]*lam[j]*lam[k]
        h += Q(t[i]*t[j]*t[k], 4)
        h += (t[i]*G[j][k]+t[j]*G[k][i]+t[k]*G[i][j])/2
        h += z*det((i, j, k), J)/det(J, J)
        return h/5
    return table(8, coeff)


def ungraded_irrational():
    for m in (7, 14):
        yield "C7m%d" % m, near(7, m)
    for i, T in enumerate(paired(cyclic(6), [1, 3, 5])):
        yield "six%d" % i, table(8, lambda x, y, z: T[x][y][z]+3*(min(x, y, z) >= 6))
    for tag, klein in (("C4", False), ("V4", True)):
        for n, h in ((1, 0), (1, 2), (2, 0)):
            yield "%sorbit%d%d" % (tag, n, h), four_orbit(klein, n, h)
    for n in (3, 6):
        yield "FibC3m%d" % n, tensor(fib, near(3, n))
        for k in (3, 6):
            if k >= n:
                yield "twins%d%d" % (n, k), twins(n, k)
    yield "FibA4", tensor(fib, near(3, 2))
    F3 = tensor(tensor(fib, fib), fib)
    yield "equivFib3", triple_equivariantization(F3, [0, 2, 4, 6, 1, 3, 5, 7], 7)
    yield "4442", triple_equivariantization(four_orbit(True, 1, 0),
                                           [0, 2, 3, 1, 4, 6, 7, 5], 4)
    for tag, R in [("D10", dihedral(5)), ("P6", P6), ("Sp", Sp),
                   ("2D2", D2), ("E", E), ("P7", P(7)), ("H1", haagerup())]:
        yield "Fib"+tag, tensor(fib, R)
    yield "D10P", quadratic(dihedral(5), [1], [2, 3])
    yield "commonP6", common_line(0)
    yield "commonSp", common_line(1)
    yield "H4", h4()
    yield "ex", two_projected("ex")
    yield "mat", two_projected("mat")
    yield "quat", two_projected("quat")
    yield "R15", rotated()
    yield "H40", quadratic(tensor(cyclic(2), fib), [2], [0, 2]+[1, 3]*2)
    yield "R", quadratic(tensor(cyclic(2), fib), [2], [0, 2]*5+[1, 3]*8)
    yield "J6", j6_or_7(6)
    yield "L4", centralizer(4)
    yield "P14", P(14)
    yield "H8", hecke_extension(5, 7)
    yield "Fib3", F3
    yield "EE", quadratic(E, [0], [0, 1])
    yield "P15", P(15)
    yield "J7", j6_or_7(7)
    yield "J8", j8()
    yield "L33", centralizer(5)
    yield "L9", centralizer(5, True)
    yield "D14", local_d14()
    for i in range(2, 5):
        yield "EH%d" % i, extended_haagerup(i)
    from cubicsmall import candidates
    yield "cubic-pair",dict(candidates())["pair"]
    from thirteenrows import candidates as disc13
    yield "thirteen10R",dict(disc13())["thirteen10R"]
    yield "thirteen16R",dict(disc13())["thirteen16R"]
    from ncfour import quadratic17
    yield "thirteen17N",quadratic17()
    yield from silver_models((1, 3, 4, 5))
    yield "C7m42", near(7, 42)


def rotated():
    from itertools import combinations_with_replacement
    v = [1, 2, 2, 5, 7, 8, 16, 20, 24, 30]
    T = dict(zip(combinations_with_replacement(range(1, 4), 3), v))
    bits = [(0, 0), (1, 0), (1, 1), (0, 1)]

    def neg(i, j, k):
        a, b = bits[i]
        c, d = bits[j]
        e, h = bits[k]
        return (-1)**(b*d)*int(h == b ^ d and (a*c or e == a ^ c))

    def coeff(i, j, k):
        a, b, c = i % 4, j % 4, k % 4
        x, y, z = sorted([a, b, c])
        pos = T[x, y, z] if x else int(y == z)
        return Q(pos+(-1)**((i ^ j ^ k)//4)*neg(a, b, c), 2)
    return table(8, coeff)


def silver_models(indices):
    from pusilverend import silver_record, coefficients
    for r in indices:
        C = tuple(coefficients(silver_record(r)))
        yield "S"+str(r), table(8, lambda i, j, k: C[64*i+8*j+k])
