"""A bound for the two signed dimension ratios over Fibonacci."""
from collections import Counter
from fractions import Fraction as Q
from fibmoving import (shapes, lengths, gram, ONE, ZERO, add, sub, mul, div,
                       scale, sq, conj, tr, alpha, beta, inside, ROOT)


def excess(q, m):
    """q > sqrt(m)+1/8."""
    z = q-Q(1, 8)
    return z > 0 and z*z > m


def far(q, m):
    """q > (sqrt(m)+1/8)^2."""
    z = q-m-Q(1, 64)
    return z > 0 and 16*z*z > m


def budget(c, h):
    m = 2*(Q(1, c)+Q(1, h))
    return (m if c % 2 == 0 else m/4), m


def reciprocal(y, T, c, h):
    b = div(y, T)
    P = mul(alpha, sub(ONE, b))
    t = tr(P)
    k, m = budget(c, h)
    if excess(t+abs(2*t-1), 2*m):
        return
    p = mul(sq(mul(alpha, b)), sub(ONE, div((4, 0), y)))
    if tr(p)+Q(255, 256)*tr(sq(P)) > k:
        return
    return P


def second(D, T, Z, J, u, v, P, m):
    s = add((2, 0), *u)
    r = add(*v)
    S = div(sub(mul(T, s), mul(mul(D, Z), r)), scale(J, 2))
    U = mul(beta, sub(ONE, S))
    if not (abs(2*tr(P)-1) <= tr(U) <= 1
            and inside(mul(ROOT, sub(U, conj(U))))):
        return False
    w = add(mul(alpha, Z),
            scale(mul(beta, sub(mul(Z, s), mul(T, r))), Q(1, 2)))
    return not far(tr(sq(add(P, U)))+tr(mul(D, sq(div(w, J)))), m)


def run():
    count = Counter()
    out = set()
    for y, data in shapes(169, 49):
        D, t, c, h = data
        for T, Z, J in lengths(y, data):
            count["lengths"] += 1
            P = reciprocal(y, T, c, h)
            if P is None:
                continue
            count["estimates"] += 1
            for u, v in gram(data, T, Z):
                count["Gram"] += 1
                if second(D, T, Z, J, u, v, P, budget(c, h)[1]):
                    out.add((D, tuple(sorted(zip(u, v)))))
                    count["retained"] += 1
    z, w = ZERO, (2, 0)
    assert out == {((12, 0), ((z, z), (w, z), (w, ONE))),
                   ((8, 0), ((w, z), (w, ONE), (w, ONE)))}
    print("Fibonacci both A >= 32", dict(count), "up to permutation", len(out))


if __name__ == "__main__":
    run()
