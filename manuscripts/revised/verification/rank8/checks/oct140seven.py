"""The trace forms and the sign calculation at conductor 140."""
from oct140base import (G, J, ONE, add, dot, dual, gal, generators, inverse, mod,
                        mul, normalize, power, reduceq, residue_bits, scale,
                        signatures, squareclasses)
from oct140real import check, residue


def signs_at_seven():
    nonsquare = residue_bits(7)
    c = squareclasses()[4]
    assert c[3] == 1 and dot(c, nonsquare) % 2
    # The four components are x modulo 4 up to scalar, sign up to simultaneous
    # reversal, exponent of Z modulo 2, and residue character at seven.
    states = {(ONE, 0, 0, 0)}
    S = signatures()
    for i, x in enumerate(generators()[2:], 2):
        a = normalize(power(reduceq(x, 4), 15, 4), 4)
        s = S[i] ^ (255*(S[i] % 2))
        shift = (a, s, int(i == 3), nonsquare[i])
        # Each generator has order dividing four on these components.
        assert power(a, 4, 4) == ONE
        for _ in range(2):
            a, s, z, u = shift
            states |= {(normalize(mul(y, a, 4), 4), b ^ s, r ^ z, e ^ u)
                       for y, b, r, e in states}
            shift = (normalize(mul(a, a, 4), 4), 0, 0, 0)
    assert len(states) == 4096
    kept = {(x, b) for x, b, r, e in states
            if r and e and not any(x[:4]) and x[4:6] == x[6:]}
    assert len(kept) == 2 and {b for x, b in kept} == {0, 204}
    print('Conductor 140, sign calculation at seven', len(states), len(kept))


def triangular(rows):
    """Row lattice including 16 times the standard basis."""
    n = len(rows[0])
    H = [tuple(16*int(i == j) for j in range(n)) for i in range(n)]
    for x in rows:
        x = mod(x, 16)
        for j in range(n):
            a = x[j]
            if not a:
                continue
            d = H[j][j]
            t = a & -a
            if t < d:
                y = mod(scale(x, pow(a//t, -1, 16)), 16)
                x = mod(add(H[j], y, -(d//t)), 16)
                H[j] = y
            else:
                x = mod(add(x, H[j], -(a//d)), 16)
    for j in range(n):
        for i in range(j):
            a = H[i][j]//H[j][j]
            if a:
                H[i] = mod(add(H[i], H[j], -a), 16)
    return tuple(H)


H6 = ((4, 4, 2, 2, 6, 6),
      (0, 8, 0, 0, 0, 0),
      (0, 0, 4, 0, 4, 8),
      (0, 0, 0, 4, 0, 12),
      (0, 0, 0, 0, 8, 8),
      (0, 0, 0, 0, 0, 16))
H4 = ((2, 2, 6, 6), (0, 4, 0, 12), (0, 0, 8, 8), (0, 0, 0, 16))


def test(k, d, v):
    t = 1 << (k-4)
    q = 16*t
    beta = scale(d, t)+v
    ib = inverse(beta, q)

    def quotient(x):
        y = mul(x, ib, q)
        assert all(a % t == 0 for a in y[4:])
        return mod(y[:4], 16)+tuple(a//t for a in y[4:])

    ratios = [quotient(gal(beta, g)) for g in G]
    rows = [(0, 0, 8, -8, 0, 0), (0, 0, 8, 0, -8, 0), (0, 0, 8, 0, 0, -8)]
    for y in ratios:
        a = dual(y)
        rows.append((a[0]-a[2], a[1]-a[3])+a[4:])
    assert triangular(rows) == H6
    if k != 5:
        return
    assert all((y[i]-y[0]) % 4 == 0 for y in ratios for i in J)
    imaginary = [y[4:] for y in ratios]
    assert triangular(imaginary) == H4

    # theta U = -U, theta V = V, 4 | U, 2 | V.
    # The norm test forces a, b, c+e odd. Test generators of the span.
    for a, b, c, e in ((1, 1, 0, 1), (2, 0, 0, 0), (0, 2, 0, 0),
                       (0, 0, 1, 1), (0, 0, 0, 2)):
        x = (4*a, 4*b, -4*a, -4*b, 2*c, 2*e, 2*c, 2*e)
        assert triangular(imaginary+[quotient(x)[4:]]) == H4


def run():
    signs_at_seven()
    for k in (5, 6):
        count = 0
        for d, v, h, _ in residue(k):
            if h and check(k, d, v, 0):
                test(k, d, v)
                count += 1
        assert count == 1024
        print('Conductor 140, trace lattice at k =', k, 'checked', count)


if __name__ == '__main__':
    run()
