"""Galois comparisons for the printed C5+40 solution, over Q(sqrt(5)).

Run beside checks/izumi.py with python3 -B -E -S checks/fields40.py.
The complex conjugation comparison is also in checks/auto40.py.
"""

import izumi as z

if not __debug__:
    raise RuntimeError("Run without -O")

# Generator, multiplier of g, permutation P, exponents m,
# action on eta modulo 12 (the action on zeta).
rows = {
    "t": (1, (6, 7, 5, 4, 0, 1, 2, 3), (4, -4, 8, 10, 9, -9, 29, -29), 5),
    "j": (1, tuple(z.I), (0, 0, 6, -6, 30, -30, 12, -12), 7),
    "k": (1, tuple(z.I), (0, 0, 0, 0, 18, -18, 18, -18), 1),
    "c": (2, (4, 5, 6, 7, 3, 2, 0, 1), (3, -3, 5, -5, 4, 14, 4, -4), 11),
}


def image(name):
    # Apply the indicated automorphism to the coefficient field.
    keys = "s t imag rho X Y H q xi zeta c".split()
    old = {k: getattr(z, k) for k in keys}
    try:
        if name == "t":
            z.s = -z.s
            z.X, z.Y = z.Y, -z.X
        elif name == "j":
            z.s, z.t, z.imag = -z.s, -z.t, -z.imag
        elif name == "k":
            z.rho = -z.rho
        else:
            assert name == "c"
            z.imag = -z.imag
        z.H = z.rho * (z.phi - 1) ** 2 * z.r * z.s / 15
        z.q = (z.r - 1 + z.imag * z.t) / 4
        z.xi = (1 + z.imag * z.s) / 2
        z.zeta = (z.s + z.imag) / 2
        z.c = [z.xi] * 4 + [z.xi.bar()] * 4
        assert z.zeta == old["zeta"] ** rows[name][3]
        assert z.X**2 == (-120 + 60 * z.r + z.s * (3 * z.r - 5) * z.t) / 480
        assert z.Y == z.X * (z.s * (z.r + 1) * z.t - 4 * z.r - 8) * (z.phi - 1) / 8
        return z.tensor(), z.q, z.c
    finally:
        for k, value in old.items():
            setattr(z, k, value)


def check(B, name):
    M, q, c = image(name)
    a, perm, m, _ = rows[name]
    assert q == z.q ** (a * a)
    for i in z.I:
        assert c[i] == z.c[perm[i]]
        assert perm[i ^ 1] == perm[i] ^ 1
        assert (m[i] + m[i ^ 1] - 18 * (perm[i] - i)) % 36 == 0
    for indices, values in M.items():
        r, s, t, u = indices
        h = m[r] + m[s] - m[t] - m[u]
        assert h % 3 == 0
        scalar = z.zeta ** ((h // 3) % 12)
        target = B[tuple(perm[i] for i in indices)]
        for g in z.G:
            assert target[a * g % 5] == scalar * values[g]
    print(name, "verified on 456 x 5 coefficients")


def product(word):
    # Compose semilinearly, recording exponents modulo 12.
    a, perm, m, e = 1, tuple(z.I), (0,) * 8, 1
    for g in word:
        b, Q, n, f = rows[g]
        m = tuple((m[Q[i]] + e * n[i]) % 12 for i in z.I)
        perm = tuple(perm[Q[i]] for i in z.I)
        a, e = a * b % 5, e * f % 12
    return a, perm, m, e


def relations():
    assert product("tc")[1] == tuple(z.I)
    assert product("t" * 4)[1] == tuple(i ^ 1 for i in z.I)
    assert product("t" * 8) == (1, tuple(z.I), (6,) * 8, 1)
    assert product("jj") == product("kk") == product("")
    assert product("tj") == product("jt")
    assert product("kj") == product("jk")
    a, perm, m, e = product("kt")
    assert product("tk") == (a, perm, tuple((v + 6) % 12 for v in m), e)
    print("Semilinear sign relations verified.")


if __name__ == "__main__":
    B = z.tensor()
    for name in rows:
        check(B, name)
    relations()
