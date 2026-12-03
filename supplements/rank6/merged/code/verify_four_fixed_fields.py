"""Exact arithmetic for two distinct noninvertibles fixed by the Klein group."""
from math import gcd, isqrt


def squarefree_part(value):
    part = value
    for divisor in range(2, isqrt(value) + 1):
        square = divisor * divisor
        while part % square == 0:
            part //= square
    return part


def high_conductor_rows():
    rows = set()
    for radicand in range(2, 58):
        if squarefree_part(radicand) != radicand:
            continue
        conductor = radicand if radicand % 4 == 1 else 4 * radicand
        if not 17 <= conductor <= 57:
            continue
        for d in (1, 2):
            for m in range(1, 18):
                for n in range(m, 18):
                    if gcd(m, n) != 1 or (d == 1 and m * n % 2):
                        continue
                    F = m * m + n * n + (2 // d) ** 2
                    f = d * d * F
                    if f >= 300 or conductor * (f - 4) ** 2 * F > 16 * f * f * (F + 1):
                        continue
                    u = squarefree_part(F)
                    if radicand % u:
                        continue
                    v = radicand // u
                    for modulus in (8, 9, 25, 49):
                        left = {(F * z * z + 1) % modulus for z in range(modulus)}
                        right = {v * y * y % modulus for y in range(modulus)}
                        if left.isdisjoint(right):
                            break
                    else:
                        rows.add((conductor, d, m, n, F))
    return sorted(rows)


def fusion_parameters(d, m, n, z):
    S = m*m + n*n
    F = S + (2 // d)**2
    t = 4 // d
    numerator = 4*m*n*F*z - d*m*m*S - t*(m*m-n*n)
    k, remainder = divmod(numerator, S*S)
    if remainder or k <= 0:
        return None
    a, remainder_a = divmod(k*n*n-t, m)
    e, remainder_e = divmod(t+(k+d)*m*m, n)
    if remainder_a or remainder_e:
        return None
    return d*m+a, k*n, (k+d)*m, e-d*n


def verify():
    assert high_conductor_rows() == [
        (17, 1, 2, 3, 17), (21, 1, 1, 4, 21), (21, 2, 1, 1, 3),
        (24, 2, 1, 2, 6), (37, 1, 1, 2, 9), (40, 1, 1, 2, 9)]
    residues = []
    x, y = 1, 0
    while (x, y) not in residues:
        residues.append((x, y))
        x, y = (33*x + 136*y) % 13, (8*x + 33*y) % 13
    assert (x, y) == (1, 0)
    assert [y for x, y in residues] == [0, 8, 8, 0, 5, 5]
    for m, n in ((2, 3), (3, 2)):
        possible = [z for z in range(13) if (4*m*n*17*z - 4*(m*m-n*n)) % 13 == 0]
        assert set(possible).issubset({4, 9})
    for radicand, root, length, expected in ((37, 6, 3, 3385), (10, 3, 4, 17063)):
        x, y = root, 1
        tables = []
        for index in range(length):
            assert x*x-radicand*y*y == -1 and x % 3 == 0
            z = x//3
            if index == length-1:
                # Subsequent z increase and both putative maximal entries exceed the bound.
                assert 4*(72*z-32) > 25*(expected+3)
            for m, n in ((1, 2), (2, 1)):
                table = fusion_parameters(1, m, n, z)
                if table is not None:
                    tables.append(table)
            x, y = ((2*root*root+1)*x + 2*root*radicand*y,
                    2*root*x + (2*root*root+1)*y)
        assert min(map(max, tables)) == expected
    print("Verified the six primitive rows, the conductor-17 exclusion and both multiplicity bounds.")


if __name__ == '__main__':
    verify()
