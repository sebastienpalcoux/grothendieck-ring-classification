"""Channel, overlap and endpoint identities for the five-charge frames.

Run next to charged40.py, assoc40.py, near40.py. Standard library only.
"""

from itertools import product

from assoc40 import affine
from charged40 import (
    ONE,
    ZERO,
    G,
    adj,
    bar,
    check,
    d,
    diag,
    dp,
    hdiag,
    lin,
    mm,
    models,
    pencil,
    projection,
    q,
    root,
    scale,
    sqrt5,
    tr,
)
from near40 import N

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


a, b, c, e, unit = labels = (-3, 3, -10, 10, 15)
dims = [2 + 8 * d, 2 + 8 * d, 12 * d, 12 * d, ONE]
delta = [root(i) - root(-i) for i in labels]
den = sum(x * y * y for x, y in zip(dims, delta))
H = [
    [
        -int(i == j)
        + (1 + d * int(i == 4)) * (dims[j] + d * int(j == 4)) / (d * (d + 1))
        + 2 * delta[i] * delta[j] * dims[j] / den
        for j in G
    ]
    for i in G
]
R = mm(H, diag([root(i) for i in labels]), H)


def overlap(output, L):
    lam = root((0, -6, 6, 15, 15)[output])
    diag = lambda t: hdiag(L, t, output == 3)
    u, v = diag(c), diag(e)
    compare = u * u / lam
    vratio = v / u
    others = [s for s in L if s not in (c, e)]
    values = {c: ONE, e: vratio}
    if len(others) == 2:
        i, j = others
        values[i] = (lam / u - root(c) - vratio * root(e) + (1 + vratio) * root(j)) / (
            root(i) - root(j)
        )
        values[j] = -1 - vratio - values[i]
    elif others:
        values[others[0]] = -1 - vratio
    check(
        sum(values.values()) == 0
        and sum(root(k) * t for k, t in values.items()) == lam / u
    )
    # |beta_c|^2 = |H_cc|^2 |H_ec|^2. Determine |H_ec|^2 from the
    # adjacent overlaps by three real moments in at most three unknowns.
    m = u / root(2 * c) - root(c) * compare
    ts = [s for s in L if s != c]
    A = [
        {j: root(s * k) for j, s in enumerate(ts)} | {len(ts): v}
        for k, v in zip([-1, 0, 1], [bar(m), 1 - compare, m])
    ]
    w, nil = affine(A, len(ts))
    check(not nil and all(bar(x) == x for x in w))
    return compare * w[ts.index(e)], [values.get(j, ZERO) for j in labels]


def mixed():
    cs = [(a, b, c, e), (a, c, e), (b, c, e), (a, b, c, e), (c, e)]
    bridges = [overlap(i, L) for i, L in enumerate(cs)]
    w = [H[3][i] * H[i][2] for i in G]
    dimsY = (1 + 8 * d, 2 + 8 * d, 2 + 8 * d, 9 * d, 9 * d)
    pair = lambda t, u: [[bar(v) * z for z in u] for v in t]

    def residual(A):
        return lin((mm(adj(R), A, R), 1), (A, -1))

    base = residual(scale(pair(w, w), 1 / (72 * d)))
    columns = [
        residual(scale(pair(t, t), s * m / (2 * d * d)))
        for (m, t), s in zip(bridges, dimsY)
    ]
    m0, t0 = bridges[3]
    m1, t1 = bridges[4]
    check(all(v == bar(v) for v in t0 + t1))
    for x, y in [(t0, t1), (t1, t0)]:
        columns.append(residual(scale(pair(x, y), 9 / (2 * d))))
    rows = [
        {i: m[j][k] for i, m in enumerate(columns)} | {7: -base[j][k]}
        for j, k in product(G, repeat=2)
    ]
    point, null = affine(rows, 7)
    check(len(null) == 1 and null[0][0])
    direction = [v / null[0][0] for v in null[0]]
    t = ONE * 2 / 9 - point[0]
    check(
        [x + t * y for x, y in zip(point, direction)]
        == [ONE * 2 / 9] * 4 + [ONE * 5 / 18, ZERO, ZERO]
    )
    lam = (1 + sqrt5) / 6
    check(direction[:5] == [ONE, -lam, -lam, (5 + 2 * sqrt5) / 27, (5 - sqrt5) / 27])
    check(
        direction[5] == direction[6]
        and direction[5] ** 2 / (m0 * m1) == (15 + 5 * sqrt5) / 729
    )
    print("Mixed cap equations have rank six, with the stated origin and slopes.")


def nonzero():
    def red31(x):
        return sum(t * pow(3, j, 31) for j, t in enumerate(x.v)) * pow(x.d, -1, 31) % 31

    expected = [(17, 1, 7, 18), (5, 21, 26, 26), (23, 20, 11, 19), (2, 14, 1, 12)]
    for x, family in [(c, range(6, 12)), (e, range(12, 18))]:
        for i, j in product(family, repeat=2):
            if i != j:
                check(N[i][j][i] == N[j][j][i] == 0)
        for out, (L, S) in enumerate(
            [
                ((a, b, c, e), (x,)),
                ((a, c, e), (b, x)),
                ((b, c, e), (a, x)),
                ((a, b, c, e), (c, e)),
            ]
        ):
            lam = root((0, -6, 6, 15)[out])

            def value(spec, x=x, out=out, lam=lam):
                h = hdiag(spec, x, out == 3)
                y = h / root(2 * x)
                t = (
                    2 / (d + 1)
                    - h**2 / (3 * lam)
                    + 4 * d * (root(x) - root(-x)) * (y - bar(y)) / den
                )
                return red31(h), red31(t)

            alpha, f0 = value(L)
            beta, f1 = value(S)
            check(
                (alpha, beta, f0, f1) == expected[out]
                if x == c
                else (alpha != beta and f0 and f1)
            )
    print("Both families obey the fusion zeroes and all scalar nonvanishing tests.")


def packet(exp, C, Hs):
    rich, Z, ps = pencil(exp, C, Hs)
    thin = projection(C, -exp)
    check(tr(thin) == 1)
    h = [Hs[0][-i][i] for i in G]
    omega0 = diag([q ** (-2 * i * i % 5) * h[i] for i in G])

    def conjugate(m):
        return mm(adj(omega0), [[bar(t) for t in r] for r in m], omega0)

    check(conjugate(C) == adj(C) and conjugate(Z) == Z)
    for k in G:
        check(conjugate(Hs[k]) == scale(Hs[-k], q ** (k * k)))
        check(conjugate(ps[k]) == ps[-k])

    # The normalized bridge always points from the c-family to the e-family.
    rho = [dp(mm(thin, adj(H), rich), H) for H in Hs]
    check(all(v and v.alt() == v for v in rho))
    values = {}
    for sign in [1, -1]:
        R = lin((rich, ONE / 2), (Z, ONE * sign / 2))
        source, target = (R, thin) if exp == c else (thin, R)
        M = mm(source, adj(Hs[0]), target)
        top = dp(M, Hs[0])
        ratio = [dp(M, H) / top for H in Hs]
        check(top / rho[0] == (1 - sign / sqrt5) / 2)
        for k in G:
            weight = ratio[k] * bar(ratio[k]) * top / rho[k]
            check(weight == (1 + (-1 if k == 0 else 1) * sign / sqrt5) / 2)
            check(ratio[-k] == bar(ratio[k]) * q ** (-k * k))
        values[sign] = ratio
    return rho, values


def endpoint():
    data = {t[0]: packet(*t) for t in models()}
    rho = data[e][0]
    check(data[c][0] == rho)
    norm = [rho[0] / z for z in rho]

    def ratio(family, packet_sign, block_sign):
        d = data[family][1][packet_sign * block_sign]
        return d if packet_sign == 1 else [x.alt() for x in d]

    lam = (1 + sqrt5) / 6
    for i in [1, -1]:
        ep = ratio(e, 1, i)
        em = ratio(e, -1, i)
        total = sum(
            w * x * bar(y) * f
            for w, x, y, f in zip([4 * lam, 1, 1, 1, 1], ep, em, norm)
        )
        check(total == bar(total) and total * total / 5 == (9 + 4 * sqrt5) / 9)
        for j, s in product([1, -1], repeat=2):
            # Kernel sign on the first family is s times packet sign.
            # On the second family it is -s times packet sign.
            rr = ratio(c, -s * j, i)
            ss = ratio(e, s * i, j)
            eta = [x * bar(y) * f for x, y, f in zip(rr, ss, norm)]
            check(eta[0] == 1 and all(t * bar(t) == 1 for t in eta))
            check(all(eta[-k] == bar(eta[k]) for k in G))
            if s == -1:
                check(eta[1:] == [-1] * 4)
            else:
                x, y = [(t + bar(t)) / 2 for t in eta[1:3]]
                check(x + y == (7 - 3 * sqrt5) / 4 and x * y == (4 - 3 * sqrt5) / 4)
                check((x - y) * (x - y) == (15 + 3 * sqrt5) / 8)
    print("The paired weighted sums have square (9+4 sqrt(5))/9.")
    print("Each of the four quadrants passes both endpoint tests.")
    print("s=-1: interference ratios -1. s=+1: real parts have sum (7-3 sqrt(5))/4")
    print("and product (4-3 sqrt(5))/4, with squared difference (15+3 sqrt(5))/8.")


def qutrit():
    # For one cubic orientation. Inverting z exchanges both families and
    # the two E outputs, giving the same squared values.
    f = {s: (H[i][3] - int(s == e)) / 6 for i, s in enumerate(labels)}

    def compression(L, v=False, character=False):
        if character:
            return f[c], ZERO
        h = hdiag(L, c, v)
        lam = -ONE if v else root(2 * sum(L)) if len(L) == 3 else ONE
        if len(L) == 2 and not v:
            lam = -root(3 * sum(L))
        ac = h * h / lam
        m = h / root(2 * c) - root(c) * ac
        rest = [j for j in L if j != c]
        rows = [
            {i: root(s * t) for i, s in enumerate(rest)} | {len(rest): rhs}
            for t, rhs in zip([-1, 0, 1], [bar(m), 1 - ac, m])
        ]
        u, nil = affine(rows, len(rest))
        check(not nil and all(v == bar(v) for v in u))
        weights = dict(zip(rest, u))
        return sum(f[k] * weights.get(k, ac) for k in L), weights.get(e, ZERO)

    s = []
    for L, l in [((a, b, c, e), (c,)), ((a, c, e), (b, c)), ((b, c, e), (a, c))]:
        F, rho = compression(L)
        f1, _ = compression(l, character=len(l) == 1)
        s.append(rho / 9 + (2 * F + f1) / 3)
    r = sqrt5
    check(
        s[0] == (47 - 21 * r) / 18 and s[1] ** 2 + s[2] ** 2 == (2216 - 991 * r) / 243
    )
    fu = sum(
        f[t] * (H[2][i] * H[i][2] + 5 * int(t == c)) / 6 for i, t in enumerate(labels)
    )
    su = fu + H[2][3] * H[3][2] / 36
    sp = compression((a, b, c))[0]
    check(su == (7 - 3 * r) / 9 and sp == (11 - 5 * r) / 6)
    fv, m0 = compression((a, b, c, e), v=True)
    f1, m1 = compression((c, e), v=True)
    check(m0 == (3 - r) ** 2 / 12 and m1 == ONE * 2 / 3)
    h = (4 * fv + 5 * f1) / 9
    C = (
        2 * (8 * d + 1) * s[0] ** 2
        + 2 * (8 * d + 2) * (s[1] ** 2 + s[2] ** 2)
        + d * su**2
        + 4 * d * sp**2
    ) / (9 * d)
    check(h == (36 - 17 * r) / 27 and C == (479 * r - 1071) / 81)
    tau = (4 * m0 + 5 * m1) / 18
    off = -C - 2 * h * tau - 3 * h * h
    top = 2 * tau * tau - 5 * off
    check(
        tau == (4 - r) / 9 and off == (14 - 5 * r) / 243 and top == (56 - 23 * r) / 243
    )
    print("All individual last-label cap constants and Gram entries agree.")


if __name__ == "__main__":
    nonzero()
    mixed()
    endpoint()
    qutrit()
