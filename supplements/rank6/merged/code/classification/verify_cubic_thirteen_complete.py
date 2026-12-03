"""Reproduce the finite complementary-algebra list at cubic conductor 13."""
from fractions import Fraction
from sympy import factorint

Q = Fraction
T = Q(1, 10**6)


def valuation_two(value):
    def integer_valuation(n):
        return (n & -n).bit_length() - 1
    return integer_valuation(value.numerator) - integer_valuation(value.denominator)


def inert(p):
    return p % 13 not in (0, 1, 5, 8, 12)


def is_squarefree(n):
    return all(e == 1 for e in factorint(n).values())


def real_quadratic_options(f):
    result = []
    for d in range(5, f + 1):
        fundamental = (d % 4 == 1 and is_squarefree(d)) or (
            d % 4 == 0 and (d // 4) % 4 in (2, 3) and is_squarefree(d // 4))
        if fundamental and 2*f % d == 0:
            result.append(d)
    return result


def passes_local_tests(triple, discriminant):
    a, b, h = triple
    s = 1 - sum(Q(1, x) for x in triple)
    v = -valuation_two(s)
    if v < max(valuation_two(x) for x in triple):
        return False
    norm_class = a*b*h*discriminant
    e = valuation_two(norm_class)
    if (v-e) % 2:
        return False
    w = 2**v*s
    if (w.numerator*pow(w.denominator, -1, 4) - 2 - (norm_class >> e)) % 4:
        return False
    rational = list(triple)
    if discriminant > 1:
        f = next(x for x in triple if triple.count(x) >= 2)
        rational.remove(f)
        rational.remove(f)
        companion = rational[0]
        for prime, exponent in factorint(f).items():
            if (prime > 2 and exponent == 1 and companion % prime and
                    discriminant % prime == 0 and inert(prime)):
                return False
    for x in rational:
        other = list(triple)
        other.remove(x)
        for prime, exponent in factorint(x).items():
            if (exponent == 1 and all(y % prime for y in other)
                    and (inert(prime) or (prime != 13 and prime > 3))):
                return False
    return True


def basic(triple):
    return (1-sum(Q(1, x) for x in triple)-3*T)**2 <= Q(4,13)


def main():
    # All larger a, b, h have even larger left side by monotonicity.
    assert not basic((7,7,7)) and not basic((4,11,11))
    assert not basic((4,6,35)) and not basic((5,5,35))
    # Bounds in the common-support four-row argument.
    assert Q(4,13) < Q(5,9)**2 and 5 < Q(9,4)**2
    assert Q(5,9)+3*T+Q(27,4000) < Q(9,16)
    assert 155 < 13**2 and 1-Q(1+13,32) >= Q(9,16)
    found = {1: set(), 5: set()}
    count = 0
    for a in range(4,7):
        for b in range(a,11):
            if (a,b) in ((4,4),(4,5)):
                continue
            for h in range(b,35):
                triple = (a,b,h)
                if a*b*h % 2 or not basic(triple):
                    continue
                count += 1
                options = [1]
                for f in set(triple):
                    if triple.count(f) >= 2:
                        options.extend(real_quadratic_options(f))
                for discriminant in options:
                    if passes_local_tests(triple, discriminant):
                        found.setdefault(discriminant,set()).add(triple)
    assert count == 75
    assert found == {
        1: {(4,6,6),(4,7,7),(4,9,9),(4,10,10),(5,5,8),
            (5,5,16),(5,5,20),(6,6,6),(6,6,8)},
        5: {(4,10,10),(5,5,8),(5,5,16),(5,5,20)}}
    print("Verified 75 profiles and their thirteen surviving local algebras.")


if __name__ == "__main__":
    main()
