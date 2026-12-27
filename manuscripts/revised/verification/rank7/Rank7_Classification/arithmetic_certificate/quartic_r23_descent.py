"""Reconstruct the ordinary and signed rank-seven quartic orders.

Run with python3 quartic_r23_descent.py. The entire calculation is over
integers and rational numbers and uses only Python's standard library.
See quartic_compact_rays.tex and quartic_compact_descent.tex for the proof.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import isqrt, lcm, prod

from quartic_r23_dimensions import Pair, ordinary_spectra, signed_spectra
from quartic_r23_fields import Field, ONE, minus, square_root, squarefree


def complementary_fields(D, fs):
    if isinstance(fs, Pair):
        yield fs
        return
    a, b, c = fs
    size, rem = divmod(D.n*a*b*c, D.K.disc)
    if rem:
        return
    if square_root(size):
        yield fs
    if a != b and b != c:
        return
    if a == c:
        # A cubic factor is excluded by the small trace argument.
        assert a in (5,6,8)
    g = a if b == c else c
    for d in range(-2*b, 2*b+1):
        if -2 <= d <= 4 or (2*b) % d or size % abs(d):
            continue
        if d % 4 == 1:
            if not squarefree(abs(d)):
                continue
        elif d % 4 or d//4 % 4 not in (2, 3) or not squarefree(abs(d)//4):
            continue
        if not square_root(size//abs(d)):
            continue
        if d < 0 and (b % abs(d) or not square_root(b//abs(d))):
            continue
        if abs(d)>b:
            continue
        yield Pair(g, d, 2*b, b*b, 2)


def hnf(rows):
    """Row Hermite form via Euclidean division in successive columns."""
    A = [list(r) for r in rows]
    k = 0
    for i in range(len(A[0])):
        while True:
            candidates = [(abs(r[i]), j) for j, r in enumerate(A) if j >= k and r[i]]
            if not candidates:
                break
            _, j = min(candidates)
            A[k], A[j] = A[j], A[k]
            if A[k][i] < 0:
                A[k] = [-x for x in A[k]]
            for j, r in enumerate(A):
                if j != k and r[i]:
                    q = r[i]//A[k][i]
                    if q:
                        A[j] = [x-q*y for x, y in zip(r, A[k])]
            if all(not r[i] for r in A[k+1:]):
                k += 1
                break
        if k == len(A):
            break
    assert all(not any(r) for r in A[k:])
    return [tuple(r) for r in A[:k]]


@lru_cache(None)
def integral_basis(conductors):
    K = Field(conductors)
    rows = [v for v in product(range(0, 16, 4), *(range(16) for _ in range(3)))
            if K.integral(v)]
    assert len(rows)**2*K.disc == 4**4*prod(K.diagonal)
    return hnf(rows + [tuple(16*int(i == j) for j in range(4)) for i in range(4)])


def trace_lattice(D, fs):
    K = D.K
    if isinstance(fs, Pair):
        g, d, L, M, x = fs
        e = d % 2
        t = (d-e)//4
        r = square_root((L*L-4*M)//d)
        z = square_root((x*x-4)//d)
        assert r*r*d == L*L-4*M and z*z*d == x*x-4
        keep = (0, K.ds.index(d)+1) if x != 2 else range(4)
        extra = [(1, 0) if i in keep else ((x-z*e)//2, z) for i in range(4)]
        # Coordinates in the basis 1,(e+sqrt(d))/2 of the quadratic order.
        def mul2(u, v):
            a, b = u
            c, f = v
            return a*c+t*b*f, a*f+b*c+e*b*f

        def trace2(u):
            return Q(2*L*u[0]+(e*L-d*r)*u[1], 2*M)
    else:
        g, d, h = fs
        extra = [(1, 1)]*4

        def mul2(u, v):
            return u[0]*v[0], u[1]*v[1]

        def trace2(u):
            return Q(u[0], d)+Q(u[1], h)

    def mul(u, v):
        return (*K.mul(u[:4], v[:4]), u[4]*v[4], *mul2(u[5:], v[5:]))

    def trace(v):
        return D.trace(v[:4])+Q(v[4], g)+trace2(v[5:])

    def star(v):
        if d>=0:
            return v
        return (*v[:5],v[5]+e*v[6],-v[6])

    def form(u, v):
        return trace(mul(u, star(v)))

    # Integral span of all monomials in the Galois units.
    units = [(*w, 1, *z) for w, z in zip(D.units, extra)]
    A = hnf(units)
    while True:
        C = hnf(A + [mul(x, y) for x in A for y in units[1:]])
        if A == C:
            break
        A = C
    if any(form(x, y).denominator > 1 for x in A for y in A):
        return None

    # Intersect the maximal order with the trace dual of this span.
    B = [(*v, 0, 0, 0) for v in integral_basis(K.ds)]
    B += [tuple(int(i == j) for i in range(7)) for j in range(4, 7)]
    for a in A:
        row = [form(a, b) for b in B]
        m = lcm(*(t.denominator for t in row))
        if m > 1:
            lifted = [(int(x*m) % m, *b) for x, b in zip(row, B)]
            H = hnf(lifted + [(m, 0, 0, 0, 0, 0, 0, 0)])
            B = [r[1:] for r in H[1:]]
            assert len(B) == 7
    # Orthogonal complement of the unit. This time impose exact equality.
    assert all(trace(v).denominator == 1 for v in B)
    H = hnf([(int(trace(v)), *v) for v in B])
    assert H[0][0] == 1 and len(H) == 7
    return [v[1:] for v in H[1:]], form, mul, star


def gram_schmidt(G):
    """Diagonal squared lengths and the usual coefficients below them."""
    n = len(G)
    R = [[Q(0)]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            q = G[i][j]-sum(R[i][k]*R[j][k]*R[k][k] for k in range(j))
            R[i][j] = q if i == j else q/R[j][j]
        assert R[i][i] > 0
    return R


def reduce_basis(B, form):
    # Only integral transvections and exchanges are used.
    n = len(B)
    G = [[form(x, y) for y in B] for x in B]
    k = 1
    while k < n:
        R = gram_schmidt(G)
        for j in range(k-1, -1, -1):
            q = round(R[k][j])
            if q:
                B[k] = tuple(x-q*y for x, y in zip(B[k], B[j]))
                for i in range(n):
                    G[k][i] -= q*G[j][i]
                for i in range(n):
                    G[i][k] -= q*G[i][j]
                for i in range(j):
                    R[k][i] -= q*R[j][i]
                R[k][j] -= q
        if R[k][k] < (Q(3, 4)-R[k][k-1]**2)*R[k-1][k-1]:
            B[k], B[k-1] = B[k-1], B[k]
            G[k], G[k-1] = G[k-1], G[k]
            for row in G:
                row[k], row[k-1] = row[k-1], row[k]
            k = max(1, k-1)
        else:
            k += 1
    assert G == [[form(x, y) for y in B] for x in B]
    return gram_schmidt(G)


def sphere(B, form):
    n = len(B)
    R = reduce_basis(B, form)
    x = [0]*n

    def recurse(i, remaining):
        if i < 0:
            if remaining == 0:
                v = tuple(sum(a*b for a, b in zip(x, row)) for row in zip(*B))
                assert form(v, v) == 1
                yield v
            return
        c = sum((R[j][i]*x[j] for j in range(i+1, n)), Q(0))
        r = isqrt(int(remaining/R[i][i]))+1
        lo = -c//1
        for z in range(lo-r, lo+r+1):
            x[i] = z
            rest = remaining-R[i][i]*(z+c)**2
            if rest >= 0:
                yield from recurse(i-1, rest)
    yield from recurse(n-1, Q(1))


def frames(vectors, form, remaining=6):
    if not remaining:
        yield ()
        return
    for i, x in enumerate(vectors):
        if len(vectors)-i < remaining:
            break
        orthogonal = [y for y in vectors[i+1:] if form(x, y) == 0]
        for tail in frames(orthogonal, form, remaining-1):
            yield (x, *tail)


def odd_diagonals(basis, form, mul, signed):
    # The bilinear trace of a triple is symmetric.
    odd = 0
    for i, j, k in combinations_with_replacement(range(6), 3):
        value = form(mul(basis[i], basis[j]), basis[k])
        if value.denominator != 1 or (not signed and value < 0):
            return None
        if i == k:
            odd += int(value) % 2
    return odd


def positive_check(D, fs, basis, form, mul, counts):
    """Analyze the positive realization of every integral table."""
    ds = D.K.ds
    costs = tuple(c*x for c,x in zip(ds,D.energy(fs)))
    if max(costs)>1:
        assert ds==(5,40,40) and costs==(1,2,2)
        counts[ds, "first moment"] += 1
        return
    unit = (*ONE,1,1,0)
    if ds==(8,12,24):
        # Saturation of S at conductor twelve forces the V coefficient to vanish.
        assert costs[1]==1
        for signs in product((-1,1),repeat=6):
            v = tuple(a+sum(i*j for i,j in zip(z,signs))
                      for a,z in zip(unit,zip(*basis)))
            assert D.K.mul(v[:4],D.adj)[2]!=0
            counts[ds, "second moment"] += 1
        return
    assert ds==(5,15,15)
    # The seven diagonal support lengths distinguish the seven even labels.
    X = (unit,*basis)
    Y = {sum(form(mul(x,x),y)>0 for y in X):x for x in X}
    assert sorted(Y)==list(range(1,8))
    A = [Y[1+min(2*i,13-2*i)] for i in range(7)]
    assert A[0]==unit
    for i,j,k in product(range(7),repeat=3):
        value = form(mul(A[i],A[j]),A[k])
        assert value==int(abs(i-j)<=k<=min(i+j,13-i-j))
    counts[ds, "adjoint"] += 1


def reconstruct(D, fs, counts, signed=False):
    kind = "signed" if signed else ("cyclic" if D.K.cyclic else "biquadratic")
    counts[kind, "algebras"] += 1
    lattice = trace_lattice(D, fs)
    if lattice is None:
        return
    B, form, mul, star = lattice
    cols = []
    for v in sphere(B, form):
        if signed:
            if D.K.sign(v[:4]) > 0:
                cols.append(v)
        elif D.K.sign(minus(v[:4], ONE)) >= 0:
            cols.append(v)
    for basis in frames(cols, form):
        if any(star(v) not in basis for v in basis):
            continue
        counts[kind, "frames"] += 1
        n = odd_diagonals(basis, lambda x,y:form(x,star(y)), mul, signed)
        if n is not None:
            counts[kind, "integral tables"] += 1
            if not signed:
                positive_check(D, fs, basis, form, mul, counts)
            yield n


def main():
    if not __debug__:
        raise RuntimeError("The arithmetic certificate uses Python assertions")
    counts = Counter()
    left = []
    signed = []
    for D, fs in ordinary_spectra(counts):
        for algebra in complementary_fields(D, fs):
            odd = tuple(sorted(reconstruct(D, algebra, counts)))
            if not odd:
                continue
            left.append((D.K.ds, D.w, D.n, algebra, odd))
            if D.n%2:
                # The four Perron rows transfer to dyadic singleton blocks.
                continue
            for E, pair in signed_spectra(D, algebra, counts):
                signs = tuple(sorted(reconstruct(E, pair, counts, signed=True)))
                signed.append((D.K.ds, E.w, E.n, pair, signs))
                assert set(odd).isdisjoint(signs)

    bi = (8, 12, 24)
    cyc = (5, 40, 40)
    adj = (5, 15, 15)
    assert sorted(left) == [
        (adj, (480, 120, 60, 60), 50625, Pair(5,5,15,45,3), (4,)),
        (cyc, (423680, 189440, 113920, 70400), 40960000, (5, 8, 8), (1, 1)),
        (bi, (526848, 186240, 152064, 107520), 21233664,
         Pair(4, 8, 48, 288, 6), (2,)),
    ]
    assert signed == [
        (bi, (7680, 1920, 1536, 1536), 21233664, Pair(4, 8, 24, 72, 6), (1,)),
    ]
    ordinary_stages = ("rays", "dimensions", "rational", "mixed", "algebras",
                       "frames", "integral tables")
    signed_stages = ("signed dimensions", "signed mixed axes", "signed mixed spectra")
    for name, ds, first, second in [
        ("biquadratic", bi, (164947, 1041, 130, 33, 91, 157, 1), (172, 11, 1)),
        ("cyclic", cyc, (73204, 103, 40, 20, 50, 229, 3), (50, 3, 0)),
    ]:
        assert tuple(counts[name, key] for key in ordinary_stages) == first
        assert tuple(counts[ds, key] for key in signed_stages) == second
        print("Quartic", name, first, second)
    assert tuple(counts["signed", key] for key in ordinary_stages[-3:]) == (1, 1, 1)
    assert counts[cyc,"first moment"]==2 and counts[bi,"second moment"]==64
    assert counts[adj,"adjoint"]==1
    print("Quartic descent complete. The unique table is the level 13 adjoint ring.")


if __name__ == "__main__":
    main()
