"""The rank-26 Klein datum, in the original numbering (tensor unit 1).

Elements are rational coefficient tuples in ascending powers of zeta_24.
All fusion coefficients are derived from the two modular matrices.
"""

from fractions import Fraction as F
from functools import cache, lru_cache
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


R = range(26)
zero = (F(0),) * 8
one = (F(1),) + zero[1:]


def rational(a):
    return (F(a),) + zero[1:]


def scale(x, a):
    return tuple(a * t for t in x)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def reduce24(v):
    for i in reversed(range(8, len(v))):
        v[i - 4] += v[i]
        v[i - 8] -= v[i]
    return tuple(v[:8])


@cache
def zeta(i):
    v = [F(0)] * 24
    v[i % 24] = F(1)
    return reduce24(v)


@lru_cache(32768)
def mul(x, y):
    if x == zero or y == zero:
        return zero
    v = [F(0)] * 15
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                if b:
                    v[i + j] += a * b
    return reduce24(v)


def total(terms):
    return tuple(sum(row, F(0)) for row in zip(*terms)) or zero


def gal(x, j):
    return total(scale(zeta(i * j), t) for i, t in enumerate(x) if t)


@lru_cache(4096)
def conj(x):
    return gal(x, -1)


@lru_cache(4096)
def inv(x):
    a = one
    for j in (5, 7, 11, 13, 17, 19, 23):
        a = mul(a, gal(x, j))
    n = mul(x, a)
    assert n == rational(n[0]) and n[0]
    return scale(a, 1 / n[0])


# Dictionary for 24*S with triples (a,b,c) giving a+b sqrt(2)+c i.
alphabet = ".ABCDEFGHIJKLMNOPQRSTUVWXYZ"
triples = [
    (0, 0, 0),
    (-8, 0, 0),
    (-6, 0, -6),
    (-6, 0, 0),
    (-6, 0, 6),
    (-4, 0, 0),
    (-4, 3, 0),
    (-2, 0, -6),
    (-2, 0, 0),
    (-2, 0, 6),
    (0, -6, 0),
    (0, -3, 0),
    (0, 0, -12),
    (0, 0, -6),
    (0, 0, 6),
    (0, 0, 12),
    (0, 3, 0),
    (0, 6, 0),
    (2, 0, -6),
    (2, 0, 0),
    (2, 0, 6),
    (4, 0, 0),
    (4, 3, 0),
    (6, 0, -6),
    (6, 0, 0),
    (6, 0, 6),
    (8, 0, 0),
]
rows = """
FFSSHSSHUUUUEEEEPPPPCCVVJJ
FFSSSSSSUUUUUUUUPPPPXXVVQQ
SSEETEERUUUUUUUUMNMNBDHH..
SSEEGEEIUUUUEEEEMNMNYWHH..
HSTG.RI.ZAAZ....NMMN..SH..
SSEEREETUUUUUUUUNMNMDBHH..
SSEEIEEGUUUUEEEENMNMWYHH..
HSRI.TG.ZAAZ....MNNM..SH..
UUUUZUUZEEZZAAUU......EE..
UUUUAUUAEEZZZZEE......EE..
UUUUAUUAZZEEEEZZ......EE..
UUUUZUUZZZEEUUAA......EE..
EUUE.UE.AZEUOL........UE..
EUUE.UE.AZEULO........UE..
EUUE.UE.UEZA..OL......UE..
EUUE.UE.UEZA..LO......UE..
PPMMNNNM........KKKKNMPPQJ
PPNNMMMN........KKKKMNPPQJ
PPMMMNNN........KKKKMNPPJQ
PPNNNMMM........KKKKNMPPJQ
CXBY.DW.........NMMN..XC..
CXDW.BY.........MNNM..XC..
VVHHSHHSEEEEUUUUPPPPXXFFJJ
VVHHHHHHEEEEEEEEPPPPCCFFQQ
JQ..............QQJJ..JQ..
JQ..............JJQQ..JQ..
""".split()
T = (
    12,
    0,
    0,
    12,
    21,
    0,
    12,
    21,
    4,
    16,
    8,
    20,
    5,
    5,
    13,
    13,
    6,
    6,
    18,
    18,
    9,
    9,
    12,
    0,
    18,
    0,
)
sqrt2 = add(zeta(3), zeta(-3))
entries = {
    s: tuple(F(t, 24) for t in (a, b, 0, b, 0, -b, c, 0))
    for s, (a, b, c) in zip(alphabet, triples)
}
S = [[entries[t] for t in row] for row in rows]
dims = [mul(S[1][j], inv(S[1][1])) for j in R]
dual = [S.index([conj(t) for t in row]) for row in S]


def verlinde():
    table = [[[0] * 26 for _ in R] for _ in R]
    # Multiply by 24^3 before contraction to keep the inner loop integral.
    den = 24**3

    @cache
    def term(a, b, c, d):
        x = mul(mul(entries[a], entries[b]), mul(conj(entries[c]), inv(entries[d])))
        assert all(den % t.denominator == 0 for t in x)
        return tuple((i, int(t * den)) for i, t in enumerate(x) if t)

    for i in R:
        for j in range(i, 26):
            for k in R:
                value = [0] * 8
                for a, b, c, d in zip(rows[i], rows[j], rows[k], rows[1]):
                    for t, s in term(a, b, c, d):
                        value[t] += s
                assert not any(value[1:]) and value[0] >= 0 and value[0] % den == 0
                table[i][j][k] = table[j][i][k] = value[0] // den
    return table


N = verlinde()


def verify():
    for i, j in product(R, repeat=2):
        assert S[i][j] == S[j][i]
        assert total(mul(a, conj(b)) for a, b in zip(S[i], S[j])) == rational(i == j)
        y = total(mul(mul(a, b), zeta(t)) for a, b, t in zip(S[i], S[j], T))
        assert y == mul(S[i][j], zeta(-3 - T[i] - T[j]))
        assert N[i][j][1] == (dual[i] == j) and N[1][i][j] == (i == j)
    print("Verified rank-26 S, T, charge exp(-pi i/4), and Verlinde rules.")


def check_low():
    """Compare the proposed low columns with induction and simple currents."""
    d = add(rational(4), scale(sqrt2, 3))
    dc = gal(d, 5)
    plus = mul(zeta(6), sqrt2)
    # Forgetful restrictions, in order 1,h,g,hg,X,Y.
    low_F = {
        1: (1, 0, 0, 0, 0, 0),
        0: (0, 1, 0, 0, 0, 0),
        23: (1, 0, 0, 0, 2, 2),
        22: (0, 1, 0, 0, 2, 2),
        25: (1, 1, 0, 0, 2, 2),
        24: (0, 0, 1, 1, 2, 2),
        18: (0, 0, 1, 0, 1, 1),
        19: (0, 0, 1, 0, 1, 1),
        16: (0, 0, 0, 1, 1, 1),
        17: (0, 0, 0, 1, 1, 1),
    }
    # Pure labels by (summand count, difference, h-monodromy).
    p = {}
    for a, b in [(2, 3), (5, 6)]:
        p[a] = p[b] = 1, 1 if a == 2 else -1, 1
    for a in [4, 7, 20, 21]:
        p[a] = 1 if a < 20 else 3, 1 if a in [4, 20] else -1, -1
    for a in range(8, 16):
        p[a] = 2, 0, 1 if a < 12 else -1
    assert set(low_F) | set(p) == set(R)
    # Character values (h,g,X), with Y=gX.  Translating the induction
    # labels by the semion does not change their entries on this factor.
    for j, h, g, x in [
        (1, 1, 1, d),
        (23, 1, 1, dc),
        (25, -1, 1, zero),
        (24, -1, -1, zero),
        (18, 1, -1, conj(plus)),
        (19, 1, -1, plus),
    ]:
        chi = [one, rational(h), rational(g), rational(g * h), x, scale(x, g)]
        f = total(mul(v, conj(v)) for v in chi)
        for k in R:
            if k in low_F:
                obj = low_F[k]
            else:
                b, r, _ = p[k]
                obj = (0, 0, 0, 0, (b + r) // 2, (b - r) // 2)
            val = total(scale(v, c) for v, c in zip(chi, obj))
            assert S[j][k] == mul(sqrt2, mul(val, inv(f)))
    obj = dict(low_F)
    for k, (b, r, _) in p.items():
        obj[k] = (0, 0, 0, 0, (b + r) // 2, (b - r) // 2)
    for k in R:
        e = p[k][2] if k in p else (-1 if k in (24, 25) else 1)
        for i, j in [(1, 0), (23, 22), (18, 16), (19, 17)]:
            assert S[j][k] == scale(S[i][k], e)
    return obj


def check_symmetries():
    """Generate the neutral sector and test every dimension/twist match."""
    neutral = {j for j in R if S[0][j] == S[1][j]}
    assert all(N[j][dual[j]][8] or N[j][dual[j]][11] for j in R if j > 1)
    assert N[11][11][8] and N[8][8][9]
    assert {j for j in R if N[8][8][j] or N[8][9][j]} == neutral
    assert [j for j in R if T[j] in (4, 10, 22)] == [8]
    for sector, size in [(R, 8), (neutral, 2)]:
        groups = {}
        for j in sector:
            groups.setdefault((dims[j], T[j]), []).append(j)
        domain = [j for block in groups.values() for j in block]
        valid = set()
        for blocks in product(*(permutations(s) for s in groups.values())):
            perm = dict(zip(domain, (j for block in blocks for j in block)))
            if all(S[perm[i]][perm[j]] == S[i][j] for i in sector for j in sector):
                valid.add(tuple(perm[j] for j in sorted(sector)))
        assert len(valid) == size
        assert tuple(dual[j] for j in sorted(sector)) in valid
        if size == 8:
            for a, b in [(12, 13), (14, 15)]:
                swap = list(R)
                swap[a], swap[b] = b, a
                assert tuple(swap) in valid
    print("Verified sector generation and the two symmetry groups.")


def check_split(obj):
    """Indicators from restriction into the Klein ring, then Ising splitting."""
    root = inv(sqrt2)
    I = {}
    for n in range(1, 25):
        for p, k in product(range(2), repeat=2):
            pair = []
            for x in (4, 5):
                pair.append(
                    mul(
                        root,
                        total(
                            scale(
                                mul(S[1 - k][j], zeta(n * (T[j] + 6 * a))),
                                (-1) ** (p * a) * obj[j][x ^ a],
                            )
                            for a, j in product(range(2), R)
                        ),
                    )
                )
            assert pair[0] == pair[1]
            I[n, p, k] = pair[0]
        u = 1 + 2 * (n % 3 == 0)
        if n % 2:
            a = 1 if n % 3 == 0 else 1 - (1 if n % 8 in (1, 7) else -1)
            q = rational(a), rational(-a)
        elif n % 4:
            q = zero, zero
        elif n % 8:
            q = rational(4), scale(sqrt2, u)
        else:
            q = add(rational(4), scale(sqrt2, u)), zero
        assert (I[n, 0, 0], I[n, 0, 1]) == q
    assert I[2, 1, 0] == zeta(-3) and I[2, 1, 1] == zeta(3)
    assert I[3, 1, 0] == zeta(6)

    def split(n, p=0, b=0, e=1):
        if n % 2:
            return zero
        m = 3 * e * n // 2
        j = 1 + (n - 1) % 24
        return scale(
            mul(
                root,
                total(
                    mul(
                        I[j, p, k],
                        add(scale(zeta(m), (-1) ** k), scale(zeta(-m), (-1) ** b)),
                    )
                    for k in (0, 1)
                ),
            ),
            F(1, 2),
        )

    for n in range(1, 49):
        u = 1 + 2 * (n % 3 == 0)
        q = zero
        if n % 8 == 4:
            q = scale(zeta(6), -u * (-1) ** (n // 8))
        if not n % 8:
            q = scale(add(scale(sqrt2, 2), rational(u)), (-1) ** (n // 8))
        assert split(n) == q
        assert (q == add(rational(3), scale(sqrt2, 2))) == (n == 48)
    assert split(2, 1, 0, -3) == scale(zeta(-3), -1)
    assert [split(4, p, b, -3) for b, p in product(range(2), repeat=2)] == [
        zeta(-6),
        zero,
        scale(mul(sqrt2, zeta(6)), 2),
        zero,
    ]
    print("Verified restriction traces, the Ising splitting formula and exponent 48.")


def dot(x, y):
    return total(mul(a, b) for a, b in zip(x, y))


def diag(x, k, twists=T):
    return [mul(a, zeta(k * t)) for a, t in zip(x, twists)]


def check_compression():
    """S coefficients between twist translates of low S-columns.

    On the left contract the proposed S.  On the right reduce a word
    modulo 24 and evaluate it from low rows only in the full center.
    """
    sm = [[scale(sqrt2, F((-1) ** (i * j), 2)) for j in (0, 1)] for i in (0, 1)]
    tm = [0, 6]
    basis = [(i, a) for i in (1, 0, 18, 16) for a in range(6 if i <= 1 else 2)]

    # The orthogonal complement of the 24-dimensional span is carried
    # by the two difference vectors, and has no component mapping into it.
    for x, y in [(12, 13), (14, 15)]:
        for j in R:
            assert sub(S[x][j], S[y][j]) == scale(zeta(6), int(x == j) - int(y == j))

    @cache
    def st(i, a):
        return diag(S[i], a)

    for j, b in basis:
        v = [dot(row, st(j, b)) for row in S]
        for i, a in basis:
            # Matrix w=S T^a S T^b S has columns (-b,ab-1),(1,-a).
            c = a * b - 1
            q = next(u for u in range(24) if (-b + u * c) % 2 and (-b + u * c) % 3)
            x = (-b + q * c) % 24
            assert x * x % 24 == 1
            m, n = (c * x) % 24, ((1 - a * q) * x) % 24
            # w=T^(-q) S T^(-m) S H(-x) T^n.
            # Keep an off-diagonal semion entry if the diagonal vanishes.
            sv = [dot(row, diag(sm[0], b, tm)) for row in sm]
            for e in (0, 1):
                w = dot(diag(sm[e], a, tm), sv)
                if w != zero:
                    break
            assert w != zero
            lhs = mul(w, dot(st(i, a), v))
            outer = zeta(n * T[j] - q * (tm[e] + T[i]))
            sem = dot(diag(sm[e], -m, tm), [gal(v0, -x) for v0 in sm[0]])
            low = dot(diag(S[i], -m), [gal(v0, -x) for v0 in S[j]])
            rhs = mul(outer, mul(sem, low))
            assert lhs == rhs, (i, a, j, b, lhs, rhs)
    print("Verified low columns and all 256 compression identities.")


def check_pure():
    # Upper triangle, a pair (u,v) means u * all ones + i v * [[1,-1],[-1,1]].
    groups = [(2, 5), (4, 7), (20, 21), (9,), (10,), (12, 13), (14, 15)]
    blocks = [
        [-4, (2, 6), (-6, -6), 4, 4, 4, 4],
        [0, 0, -8, -8, 0, 0],
        [0] * 5,
        [-4, 8, 8, -4],
        [-4, -4, 8],
        [(0, 12), 0],
        [(0, 12)],
    ]
    for a, g in enumerate(groups):
        for b, h in enumerate(groups[a:]):
            c = blocks[a][b]
            u, v = c if isinstance(c, tuple) else (c, 0)
            for i, r in enumerate(g):
                for j, s in enumerate(h):
                    assert scale(S[r][s], 24) == add(
                        rational(u), scale(zeta(6), (-1) ** (i + j) * v)
                    )
    pairs = [
        (1, 0),
        (23, 22),
        (18, 16),
        (19, 17),
        (2, 3),
        (5, 6),
        (9, 8),
        (10, 11),
        (4, 4),
        (7, 7),
        (20, 20),
        (21, 21),
        (24, 24),
        (25, 25),
        (12, 13),
        (14, 15),
    ]
    for a, b in pairs:
        assert N[0][a][b] == 1 and N[0][b][a] == 1
        for j in R:
            assert mul(S[b][j], S[1][j]) == mul(S[a][j], S[0][j])


def indicator(k, n=2, j=1):
    return total(
        scale(mul(mul(S[j][a], S[1][b]), zeta(n * (T[a] - T[b]))), N[a][b][k])
        for a, b in product(R, repeat=2)
        if N[a][b][k]
    )


def check_algebras():
    assert N[8][24][25] == 4
    assert [indicator(j) for j in (8, 24, 25, 23)] == [
        rational(k) for k in (1, -1, 1, 1)
    ]
    assert N[23][23][23] == 8
    assert indicator(23, 2, 23) == zero and indicator(23, 3) == rational(2)
    assert [j for j in R if T[j] == 0] == [1, 2, 5, 23, 25]
    assert dual[2] == 5 and N[2][2][2] == N[5][2][2] == 0
    # Relative dimensions in the basis (1,sqrt(2)).
    d = dims[2]
    assert d == add(rational(4), scale(sqrt2, 3))

    def positive(x):
        a, b = x[0], x[1]
        assert x == add(rational(a), scale(sqrt2, b))
        return (
            a * a >= 2 * b * b
            if a >= 0 and b < 0
            else (a >= 0 or b > 0 and 2 * b * b >= a * a)
        )

    tests = {}
    for s, t, u in product(range(7), range(3), range(3)):
        b = total([one, scale(d, 2 * s), scale(dims[23], t), scale(dims[25], u)])
        if positive(sub(scale(d, 12), b)):
            v = mul(scale(d, 12), inv(b))
            x = mul(v, v)
            if all(y.denominator == 1 for y in x) and positive(sub(x, gal(x, 5))):
                tests[s, t, u] = x
    assert tests == {
        (0, 0, 0): scale(mul(d, d), 144),
        (1, 0, 0): rational(32),
        (0, 1, 0): rational(8),
        (0, 1, 1): rational(2),
    }
    seq = [1, 0, 2, 5, 16, 18]

    def gram(i, j):
        return int(i == j) + N[23][i][j]

    assert [[gram(i, j) for j in seq] for i in seq] == [
        [1, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0],
        [0, 0, 1, 0, 1, 1],
        [0, 0, 0, 1, 1, 1],
        [0, 0, 1, 1, 3, 2],
        [0, 0, 1, 1, 2, 3],
    ]
    assert gram(16, 17) == gram(18, 19) == 3 and gram(2, 3) == gram(5, 6) == 1
    print("Verified indicators, possible algebra dimensions and free-module Gram.")


def check_fermion():
    import json
    from itertools import combinations_with_replacement
    from pathlib import Path

    reps = [1, 2, 5, 8, 10, 16, 17, 23]
    assert [N[0][j].index(1) for j in reps] == [0, 3, 6, 9, 11, 18, 19, 22]

    def chi(i, j):
        return mul(S[i][j], inv(S[1][j]))

    def code(j):
        return total(mul(chi(i, j), conj(chi(i, j))) for i in reps)

    q = add(rational(1224), scale(sqrt2, 864))
    assert [code(j) for j in reps] == [q] + list(
        map(rational, [36, 36, 9, 9, 8, 8])
    ) + [gal(q, 5)]
    assert dual[16] == 17 and all(chi(16, j) != chi(17, j) for j in (2, 5))
    assert all(zero in [chi(i, j) for i in reps] for j in (8, 10, 16, 17))
    diff = sub(inv(q), inv(gal(q, 5)))
    assert scale(mul(diff, diff), 8) == rational(F(16, 9))

    ids = [1, 0, 2, 5, 3, 6, 8, 10, 9, 11, 17, 16, 19, 18, 23, 22]
    assert set(ids) == {j for j in R if S[0][j] == S[1][j]}
    atlas = json.loads(
        Path(__file__).with_name("F16_00405_certificate.json").read_text()
    )
    assert atlas["id"] == "F16-00405" and len(atlas["lifts"]) == 1
    assert list(map(F, atlas["twistPhaseFractions"])) == [F(T[j], 24) for j in ids]
    lift = atlas["lifts"][0]
    for p, (i, j) in enumerate(combinations_with_replacement(ids, 2)):
        a, b = lift["offsets"][p : p + 2]
        expected = [0] * 26
        for k, v in zip(lift["terms"][a:b:2], lift["terms"][a + 1 : b : 2]):
            expected[ids[k]] = v
        assert expected == N[i][j]
    cond = atlas["condensation"]
    assert [ids[j] for j, n in enumerate(cond["multiplicities"]) for _ in range(n)] == [
        1,
        23,
    ]
    assert cond["condensateIds"] == ["F04-00005"]
    print("Verified fermion quotient and Atlas comparison for F16-00405.")


if __name__ == "__main__":
    verify()
    obj = check_low()
    check_symmetries()
    check_split(obj)
    check_pure()
    check_compression()
    check_algebras()
    check_fermion()
