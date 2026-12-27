"""Two contractions and two equivalences for the printed C5+40 model.

Run beside checks/izumi.py with python3 -B -E -S checks/auto40.py.
The same homogeneous norm bound applies to the shorter comparisons.
"""

from izumi import I, charge, p, r, s, imag, phi, rho, shapes, tensor, zeta, zero

if not __debug__:
    raise RuntimeError("Run without -O")


def contractions(B):
    # Here the pairs of indices are (r,s), (t,u).
    A, S1, _ = shapes()
    code = [
        (10, 4, 30, 32),
        (10, 4, 36, 26),
        (30, 32, 54, 56, 28, 34),
        (36, 26, 28, 34, 60, 50),
    ]
    vals = {(rho**j * zeta**k).a: 1 + 12 * j + k for j in range(5) for k in range(12)}
    assert len(vals) == 60
    for i in I:
        j = i ^ 1
        v = [S1[i, k, i, k] for k in I if (i, k, i, k) in S1]
        assert sorted(vals[x.a] for x in v) == sorted(code[i // 2])
        assert sum(v) == (-1 if i % 4 < 2 else 1) * s * phi ** (1 if i < 4 else 3)
        assert all(sum(S1.get((i, k, l, k), zero) for k in I) == 0 for l in I if l != i)
        assert (
            A[i, i, i, i] - A[i, j, i, j] - A[i, j, j, i]
            == (1 if i < 4 else -1) * imag * (r - 1) * r * s / 15
        )
        trace = sum(B[i, k, i, k][1] for k in I)
        difference = B[i, i, i, i][0] - B[i, j, i, j][0] - B[i, j, j, i][0]
        assert trace.tag == difference.tag == 0
        assert trace.a % p == (251, 229, 75, 449)[i // 2]
        assert difference.a % p == (453 if i < 4 else 88)
    print("Four partial-trace blocks and all eight compression tests verified.")


def compare(B, perm, phase, conjugate=False):
    for i in I:
        a, b = charge[i]
        j = perm[i]
        assert perm[i ^ 1] == j ^ 1
        assert (phase[i] + phase[i ^ 1] - 18 * (j - i)) % 36 == 0
        if conjugate:
            assert charge[j] == ((2 * a + b) % 3, (2 * a + 2 * b) % 3)
            assert (j < 4) != (i < 4)
        else:
            assert charge[j] == (-b % 3, a)
            assert (j < 4) == (i < 4)
            assert perm[j] == i ^ 1
            assert (phase[i] + phase[j] + phase[i ^ 1] + phase[j ^ 1]) % 36 == 18
    for indices, values in B.items():
        r, s, t, u = indices
        power = phase[r] + phase[s] - phase[t] - phase[u]
        # eta need not be adjoined. Every required power is a power of zeta.
        assert power % 3 == 0
        scalar = zeta ** ((power // 3) % 12)
        target = B[tuple(perm[i] for i in indices)]
        for g, value in enumerate(values):
            if conjugate:
                assert target[2 * g % 5] == scalar * value.bar()
            else:
                assert target[-g] == scalar * value
    title = "Conjugate equivalence" if conjugate else "Lift of inversion"
    print(title, "verified on all 456 x 5 coefficients.")


if __name__ == "__main__":
    B = tensor()
    contractions(B)
    compare(B, (2, 3, 1, 0, 6, 7, 5, 4), (1, -1, 7, 11, 13, -13, 21, -3))
    compare(B, (4, 5, 6, 7, 3, 2, 0, 1), (3, -3, 5, -5, 4, 14, 4, -4), True)
