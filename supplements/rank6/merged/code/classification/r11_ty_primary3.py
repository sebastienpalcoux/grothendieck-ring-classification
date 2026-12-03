"""Exact primary-3 positivity for the forced rank-twelve TY extension.

Standalone apart from SymPy.  All arithmetic is in Q(zeta_5); no numerical
eigenvalues or tolerances are used.  The six irreducible *-representations
are checked against every ordered product in the based ring.  Each of
the 216 triple blocks is then identified with an explicit positive matrix.
Passing this necessary condition is not a categorification certificate.
"""
from itertools import product
from math import prod
from sympy import QQ

K = QQ.cyclotomic_field(5)
z = K.unit
sqrt5 = 1 + 2 * (z + z**4)
d = 20 + 9 * sqrt5
dm = 20 - 9 * sqrt5
assert sqrt5**2 == K(5) and d * dm == K(-5)

def zero(n):
    return [[K.zero for _ in range(n)] for _ in range(n)]

def eye(n):
    return [[K(int(i == j)) for j in range(n)] for i in range(n)]

def add(A, B):
    return [[a + b for a, b in zip(ar, br)] for ar, br in zip(A, B)]

def scale(c, A):
    return [[c * a for a in ar] for ar in A]

def mul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), K.zero)
             for j in range(len(B[0]))] for i in range(len(A))]

def kron(A, B):
    return [[a * b for a in ar for b in br] for ar in A for br in B]

def tensor(matrices):
    out = [[K.one]]
    for A in matrices:
        out = kron(out, A)
    return out

def conjugate(a):
    return sum((K(c) * z**(-j) for j, c in enumerate(reversed(a.to_list()))), K.zero)

def adjoint(A):
    return [[conjugate(A[j][i]) for j in range(len(A))] for i in range(len(A))]

def nonnegative(a):
    """Exact sign test for a in Q(sqrt5), using sqrt5 > 0."""
    c = list(reversed(a.to_list()))
    c += [QQ.zero] * (4 - len(c))
    assert c[1] == 0 and c[2] == c[3]
    b = -c[2] / 2
    q = c[0] + b
    if b == 0:
        return q >= 0
    if b > 0:
        return q >= 0 or 5 * b * b >= q * q
    return q > 0 and q * q >= 5 * b * b

# Basis: g^0,...,g^4,x,s,t_0,...,t_4.
def fusion(i, j):
    if i < 5:
        if j < 5:
            return {(i + j) % 5: 1}
        if j < 7:
            return {j: 1}
        return {7 + (j - 7 + i) % 5: 1}
    if j < 5:
        if i < 7:
            return {i: 1}
        return {7 + (i - 7 - j) % 5: 1}
    if i == j == 5:
        return {**{g: 1 for g in range(5)}, 5: 40}
    if {i, j} == {5, 6}:
        return {t: 1 for t in range(7, 12)}
    if i == 5 or j == 5:
        return {6: 1, **{t: 8 for t in range(7, 12)}}
    if i == j == 6:
        return {g: 1 for g in range(5)}
    if i == 6 or j == 6:
        return {5: 1}
    return {(i - j) % 5: 1, 5: 8}

star = [(-i) % 5 if i < 5 else i for i in range(12)]
dimensions = [K.one] * 5 + [d, sqrt5] + [d / sqrt5] * 5
representations = []
for a, eps in product((d, dm), (1, -1)):
    values = [K.one] * 5 + [a, eps * sqrt5] + [eps * a / sqrt5] * 5
    representations.append((('one', a, eps), [[[v]] for v in values]))
for r in (1, 2):
    values = [[[z**(r*j), K.zero], [K.zero, z**(-r*j)]] for j in range(5)]
    values += [zero(2), zero(2)]
    values += [[[K.zero, z**(r*j)], [z**(-r*j), K.zero]] for j in range(5)]
    representations.append((('two', r), values))

assert sum(len(rep[0])**2 for _, rep in representations) == 12
for _, rep in representations:
    size = len(rep[0])
    assert rep[0] == eye(size)
    for i in range(12):
        assert adjoint(rep[i]) == rep[star[i]]
        for j in range(12):
            rhs = zero(size)
            for k, multiplicity in fusion(i, j).items():
                rhs = add(rhs, scale(K(multiplicity), rep[k]))
            assert mul(rep[i], rep[j]) == rhs

count = 0
for triple in product(representations, repeat=3):
    metadata, reps = zip(*triple)
    size = prod(len(rep[0]) for rep in reps)
    T = zero(size)
    for i in range(12):
        T = add(T, scale(K.one / dimensions[i], tensor([rep[i] for rep in reps])))
    assert T == adjoint(T)
    one = [m for m in metadata if m[0] == 'one']
    two = [m[1] for m in metadata if m[0] == 'two']
    if not two:
        a = prod(m[1] for m in one)
        eps = prod(m[2] for m in one)
        scalar = (1 + eps) * (5 + a / d)
        expected = [[scalar]]
        assert nonnegative(scalar)
    elif len(two) == 1:
        expected = zero(size)
    else:
        signs = list(product((1, -1), repeat=len(two)))
        P = zero(size)
        F = zero(size)
        for i, sign in enumerate(signs):
            P[i][i] = K(int(sum(a * s for a, s in zip(two, sign)) % 5 == 0))
            F[i][size - 1 - i] = K.one
        assert mul(P, P) == P and mul(F, F) == eye(size)
        assert mul(P, F) == mul(F, P)
        coefficient = (one[0][2] * one[0][1] / d) if one else sqrt5 / d
        assert nonnegative(1 + coefficient) and nonnegative(1 - coefficient)
        expected = scale(K(5), add(P, scale(coefficient, mul(P, F))))
    assert T == expected
    count += 1

print('Verified all six irreducible *-representations against all ordered fusion products.')
print(f'Identified all {count} primary-3 blocks with exact positive matrices.')
print('Thus every primary-n criterion passes (Huang-Liu-Palcoux-Wu, Theorem 3.9).')
print('This necessary positivity result is not a categorification certificate.')
