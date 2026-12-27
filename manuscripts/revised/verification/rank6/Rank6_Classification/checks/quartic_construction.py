"""Run python3 -B quartic_construction.py next to quartic_inputs.json.

Direct characteristic-zero checks of the ambient algebra, the two
associativity pentagons, and the three Morita algebra tests. No use
of the classification or of the modular-data search.
"""

import json
from pathlib import Path

from quartic_radicals import ONE, THREE, TWO, ZERO, I, Number, radical, roots
from quartic_wzw import (
    Free,
    J,
    Map,
    U,
    assoc,
    braid,
    change,
    check_gauge,
    direct,
    identity,
    inclusion,
    outputs,
    paths,
    places,
    tensor,
    unitor,
)

if not __debug__:
    raise RuntimeError("Run Python with assertions enabled")

data = json.loads(Path(__file__).with_name("quartic_inputs.json").read_text())
d = TWO + THREE + TWO * THREE + 2
rho = ONE + THREE
P = direct((1, 1), (3, 1))
PP = tensor(P, P)
V = direct(U, PP)
a = (inclusion(P, 0) @ inclusion(P, 0).adjoint()).scale(roots[28])
a += inclusion(P, 1) @ inclusion(P, 1).adjoint()
H = direct(U, J)
L = direct(U, J, (6, 0), (4, 2), (3, 1), (7, 1))


def ambient(x):
    """The six-summand algebra, or its first two summands."""
    roots_L = list(
        map(
            radical,
            (
                ONE,
                2 * ONE + THREE,
                3 * ONE + THREE,
                rho,
                rho / 2,
                (3 * ONE + THREE) / 2,
                THREE,
                3 * ONE,
            ),
        )
    )
    pair = tensor(x, x)

    def terms():
        for i, j, k, m, h in data["canonical"]:
            if max(i, j, k) >= len(x) - 1:
                continue
            u, v, t = x[i + 1], x[j + 1], x[k + 1]
            z = (ONE if abs(m) == 1 else I) * roots_L[h]
            yield t, places(pair)[t][u, 0, v, 0], 0, z if m > 0 else -z

    mult = Map(pair, x, terms())
    unit = inclusion(x, 0)
    ix = identity(x)
    assert mult @ unit.times(ix) == unitor(x, True)
    assert mult @ ix.times(unit) == unitor(x, False)
    assert mult @ braid(x, x) == mult
    c = assoc(x, x, x)
    assert mult @ mult.times(ix) == mult @ ix.times(mult) @ c
    delta = mult.adjoint()
    assert delta @ mult == ix.times(mult) @ c @ delta.times(ix)
    dim = 12 * ONE + 4 * THREE if x == L else 2 * ONE
    assert mult @ delta == ix.scale(dim)
    return Free(x, delta)


def block_basis(free, t):
    """The (i,j,h) channels for one row and column block of B."""
    pairs = [(None, None, 0)] if t == U else []
    for i in range(2):
        for j in range(2):
            for h in range(2):
                (dest,) = outputs(H[h + 1], t)
                if dest in outputs(P[i + 1], P[j + 1]):
                    pairs.append((i, j, h))
    out = []
    for i, j, h in pairs:
        r = H[h + 1]
        (dest,) = outputs(r, t)
        index = 0 if i is None else places(PP)[dest][P[i + 1], 0, P[j + 1], 0]
        place = places(V)[dest][int(i is not None), index]
        x = tensor(free.L, t)
        y = tensor(free.L, V)
        # The inclusion H -> L is -1 on J.
        z = -ONE if free.L == L and h else ONE
        b = Map(x, V, [(dest, places(x)[dest][r, 0, t, 0], place, z)])
        c = Map(y, t, [(t, places(y)[t][r, 0, dest, place], 0, z)])
        unit = free.lift(identity(t))
        if free.compose(c, b) != unit:
            c = c.scale(-ONE)
        assert free.compose(c, b) == unit
        out.append((b, c))
    return out


def coefficient(free):
    """B, including its unitary block test."""
    values = [ZERO] + [
        radical(Number({0: tuple(row[:4])}, row[4])) for row in data["radicands"][1:]
    ]

    def get(i):
        return values[i] if i >= 0 else -values[-i]

    labels = (U, (0, 2), (2, 0), (2, 2), (4, 2), (4, 0))
    sizes = (3, 2, 4, 4, 4, 4)
    B = Map(tensor(free.L, V), V, [])
    full = B
    assert len(data["matrices"]) == 6
    for t, n, A in zip(labels, sizes, data["matrices"]):
        basis = block_basis(free, t)
        assert len(basis) == len(A) == n and all(len(row) == n for row in A)
        C = [[get(u) + I * get(v) for u, v in row] for row in A]
        if t == U:
            assert d * C[0][0] == ONE
        for i, (b, c) in enumerate(basis):
            full += free.compose(b, c)
            for j, (_, c2) in enumerate(basis):
                assert sum(x * y.conj() for x, y in zip(C[i], C[j])) == int(i == j)
                B += free.compose(b, c2).scale(C[i][j])
    assert full == free.lift(identity(V))
    return B


def pentagons(free):
    B = coefficient(free)
    u, v = [inclusion(V, i) for i in range(2)]
    p = identity(P)
    c = braid(P, P)
    D = u @ u.adjoint() + v @ p.times(a) @ v.adjoint()
    C = u @ u.adjoint() + v @ c @ v.adjoint()
    comp = free.compose
    assert comp(B, comp(free.lift(D), B)) == free.lift(D @ C @ D)

    # Exterior output, written on W = P + P + ((P P) P).
    W = direct(P, P, tensor(PP, P))
    x, y, z = [inclusion(W, i) for i in range(3)]
    left = x @ unitor(P, True) @ u.adjoint().times(p) + z @ v.adjoint().times(p)
    right = y @ unitor(P, False) @ p.times(u.adjoint()) + z @ assoc(
        P, P, P
    ).adjoint() @ p.times(v.adjoint())
    assert left @ left.adjoint() + y @ y.adjoint() == identity(W)
    assert right @ right.adjoint() + x @ x.adjoint() == identity(W)
    l = comp(free.lift(left), comp(free.first(B, P), free.lift(left.adjoint())))
    l += free.lift(y @ a @ y.adjoint())
    q = comp(free.lift(right), comp(free.second(P, B), free.lift(right.adjoint())))
    q += free.lift(x @ x.adjoint())
    j = free.lift(y @ x.adjoint() + x @ y.adjoint() + z @ c.times(p) @ z.adjoint())
    assert comp(l, comp(q, l)) == comp(q, comp(j, q))


def read_coefficient(re, im):
    def part(rows):
        assert all(0 <= k < 16 and h > 0 for k, *_, h in rows)
        return sum((Number({k: tuple(v)}, h) for k, *v, h in rows), ZERO)

    return part(re) + I * part(im)


def morita(free, B, name):
    N = {"Ising": direct(U, (2, 0)), "eight": (0, 2), "obstruction": U}[name]
    NN = tensor(N, N)
    W = tensor(NN, N)
    NN_P = tensor(NN, P)
    src = tensor(L, N)
    domain = tensor(L, U)
    # The two diagonal pairing coefficients are positive square roots.
    b = Map(
        domain,
        NN,
        (
            (U, 0, k, radical(d if k == 0 else d * rho))
            for k in range(len(paths(NN)[U]))
        ),
    )
    if name == "Ising":
        z = {key: read_coefficient(r, i) for key, r, i in data["ising"]}

    def entries():
        for t in sorted(paths(src).keys() & paths(NN_P).keys()):
            for i, (l, _, n, _) in enumerate(paths(src)[t]):
                for j, (w, k, p, _) in enumerate(paths(NN_P)[t]):
                    if name == "Ising":
                        r, _, s, _ = paths(NN)[w][k]
                        key = "".join(str(h[0]) for h in (l, n, t, r, s, w, p))
                        c = z.pop(key)
                    else:
                        c = (
                            ONE
                            if name == "obstruction"
                            else read_coefficient(*data["eight"])
                        )
                    yield t, i, j, c

    coeff = list(entries())
    if name == "Ising":
        assert len(coeff) == 41 and not z
    else:
        assert len(coeff) == 1
    f = Map(src, NN_P, coeff)
    swap = identity(NN).times(braid(P, N))
    first, second, compose = free.first, free.second, free.compose
    if name != "obstruction":
        left = compose(first(f, N), b).then(swap).then(identity(W).times(a))
        right = compose(second(N, f), b)
        assert left == right.then(change(right.y, left.y))

    # In the second output, separate constant terms from quadratic ones.
    emb0, emb1 = [identity(W).times(inclusion(V, i)) for i in range(2)]
    l0, r0 = first(b, N), second(N, b)
    l0 = (l0 @ change(src, l0.x)).then(emb0)
    r0 = (r0 @ change(src, r0.x)).then(emb0)
    l1 = first(first(f, N), P).then(swap.times(identity(P))).then(emb1)
    r1 = first(second(N, f), P).then(emb1)
    u = second(W, B)
    C = compose(u, l0) + r0.scale(-ONE)
    Q = compose(u, compose(l1, f)) + compose(r1, f).scale(-ONE)
    if name == "obstruction":
        # Certify nonvanishing by a single radical monomial.
        k = ((0, 0), 0, 0)
        v, w = C.d[k], Q.d.get(k, ZERO)
        minor = (C.scale(w) + Q.scale(-v)).d[((6, 0), 0, 0)]
        assert minor.d == 1 and minor.data == {30: (-12, -9, 6, 5)}
    else:
        assert not (C + Q).d


def main():
    for level in (2, 10):
        check_gauge(level)
    h, l = ambient(H), ambient(L)
    print("Both WZW algebras verified.", flush=True)
    pentagons(h)
    print("Unitary associator and both pentagons verified.", flush=True)
    B = coefficient(l)
    for name in ("Ising", "eight", "obstruction"):
        morita(l, B, name)
        print("Morita test passed:", name, flush=True)


if __name__ == "__main__":
    main()
