"""Exact individual-channel cap certificate, without positivity assumptions.

The original five-eigenvalue moment equations leave a trace parameter.
Forbidden *individual* disjoint pair labels force D(1-D)(D-t)=0,
where t is rational.  Thus Tr D is rational.  Expanding the first
moment equations in Q(zeta_30) then fixes all four traces.  Their small
integral eigenspace multiplicities force D=t I.  A second forbidden
channel identity gives the full isoclinic operator, not merely its trace.

This script certifies scalar arithmetic and rational ranks.  The passage
from categorical cap identities to the polynomial is proved in
r12_algebraic_frames.tex.  It does not claim an associator construction.
"""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
from itertools import product
from sympy import Matrix, Rational

ROOT = Path(__file__).resolve().parent
source = ROOT / 'verify_near_three_channels.py'
data = {'__file__': str(source)}
with redirect_stdout(StringIO()):
    exec(source.read_text(), data)

K = data['field']
zero, one = K.zero, K.one
d = data['d']
N, dims = data['fusion'], data['dimension']
labels = tuple(data['all_exponents'])
z = [data['roots'][s % 30] for s in labels]
q = [data['pair_dim'][s] for s in labels]


def conjugate(x):
    return sum((K(a) * data['roots'][(-j) % 30]
                for j, a in enumerate(reversed(x.to_list()))), zero)


def mm(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), zero)
             for j in range(len(B[0]))] for i in range(len(A))]


delta = [v - conjugate(v) for v in z]
den = sum((a * b * b for a, b in zip(q, delta)), zero)
# Hhat = diag(v)^(-1) H diag(v), v_s=sqrt(q_s)/d.
Hhat = [[-K(int(i == j))
         + (one + d * int(labels[i] == 15))
         * (q[j] + d * int(labels[j] == 15)) / (d * (d + one))
         + 2 * delta[i] * delta[j] * q[j] / den
         for j in range(5)] for i in range(5)]

fine = tuple(data['channel_exponent'])
fine_exps = [data['channel_exponent'][j] for j in fine]
Hfine = [[K(int(i == j)) + dims[fine[j]] / q[labels.index(fine_exps[j])]
          * (Hhat[labels.index(fine_exps[i])][labels.index(fine_exps[j])]
             - K(int(fine_exps[i] == fine_exps[j])))
          for j in range(15)] for i in range(15)]
I15 = [[K(int(i == j)) for j in range(15)] for i in range(15)]
Afine = [[data['roots'][fine_exps[i] % 30] if i == j else zero
          for j in range(15)] for i in range(15)]
assert mm(Hfine, Hfine) == I15
Bfine = mm(mm(Hfine, Afine), Hfine)
assert mm(mm(Afine, Bfine), Afine) == Hfine
assert all(row[fine.index(0)] == one / d for row in Hfine)


def rational_expand(row):
    """Rows over Q(zeta30) become rational rows in the power basis."""
    coeffs = []
    for a in row:
        aa = a.to_list()
        coeffs.append([Rational(0)] * (8 - len(aa))
                      + [Rational(t) for t in aa])
    return [[a[j] for a in coeffs] for j in range(8)]


results = []
for target, family in ((6, range(6, 12)), (12, range(12, 18))):
    c = data['channel_exponent'][target]
    ci = labels.index(c)
    dp = dims[target]
    # All disjoint pair channels used in the argument really are absent.
    for i, j in product(family, repeat=2):
        if i != j:
            assert N[i][j][i] == 0 and N[j][i][i] == 0
            assert N[j][j][i] == 0
    f = [(Hhat[s][ci] - K(int(labels[s] == c))) / 6 for s in range(5)]
    Ys = (1, 2, 3, 5)
    first0 = [zero] * 5
    firstcols = []
    for Y in Ys + (4, target):
        blocks = [(m, L) for m, L in data['channels'][Y] if c in L]
        rank = N[target][4][Y]
        coeff = dims[Y] / (dp * d)
        av = [data['overlaps'](blocks[0][1], -1 if Y == 1 else 1)[c, s]
              for s in labels]
        if len(blocks) == 1:
            first0 = [x + coeff * rank * a for x, a in zip(first0, av)]
            continue
        bv = [data['overlaps'](blocks[1][1], -1 if Y == 1 else 1)[c, s]
              for s in labels]
        if Y == 4:
            first0 = [x + coeff * (rank * b + (a - b) / 6)
                      for x, a, b in zip(first0, av, bv)]
            continue
        first0 = [x + coeff * rank * b for x, b in zip(first0, bv)]
        firstcols.append([coeff * (a - b) for a, b in zip(av, bv)])

        # h=ABA is unnormalized, h^2=lambda; its diagonal is in Q(zeta30).
        alpha = data['roots'][(2 * c) % 30] * sum(
            (zz * a for zz, a in zip(z, av)), zero)
        beta = data['roots'][(2 * c) % 30] * sum(
            (zz * b for zz, b in zip(z, bv)), zero)
        hdiff = alpha - beta
        assert hdiff
        lam = data['roots'][data['twist'][Y] % 30]
        F0 = sum((ff * a for ff, a in zip(f, av)), zero)
        F1 = sum((ff * b for ff, b in zip(f, bv)), zero)
        t = -(hdiff * beta + lam * (F0 - F1)) / (hdiff * hdiff)
        expected_t = K(2) / 3 if Y != 5 else K(4) / 9
        assert t == expected_t
        cross = -lam * ((one - t) * F1 + t * F0) / (hdiff * hdiff)
        expected_cross = K(2) / 45 if Y != 5 else K(4) / 81
        assert cross == expected_cross
        # Integral multiplicities of eigenvalues 0,1,t, with trace4/3.
        multiplicities = [(n0, n1, nt)
                          for n0, n1, nt in product(range(rank + 1), repeat=3)
                          if n0 + n1 + nt == rank
                          and K(n1) + K(nt) * t == K(4) / 3]
        assert multiplicities == [(0, 0, rank)]
        # Isoclinic constants for the two complementary compressed frames.
        large_angle = cross / (t * t)
        small_angle = cross / ((one - t) * (one - t))
        assert large_angle == (K(1) / 10 if Y != 5 else K(1) / 4)
        assert small_angle == (K(2) / 5 if Y != 5 else K(4) / 25)
        results.append((target, Y, str(K.to_sympy(t)), str(K.to_sympy(cross))))

    rational_rows = []
    for s in range(5):
        rational_rows += rational_expand([firstcols[k][s] for k in range(4)]
                                        + [q[s] / (d * d) - first0[s]])
    reduced, pivots = Matrix(rational_rows).rref()
    assert pivots == (0, 1, 2, 3)
    assert reduced[:4, :4] == Matrix.eye(4)
    assert reduced[:4, 4] == Matrix([Rational(4, 3)] * 4)
    assert reduced[4:, :] == Matrix.zeros(len(rational_rows) - 4, 5)

print('Exact 15-channel half-twist and all forbidden fusion coefficients verified.')
print('Both cubic families: rational first-moment rank4; all traces=4/3.')
print('target, output, scalar compression, cross operator:', results)
print('Frame angles: B/E large1/10, small2/5; V large1/4, small4/25.')
print('These are necessary channel identities, not a categorification certificate.')
