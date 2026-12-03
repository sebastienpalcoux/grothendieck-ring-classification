"""Finite character frames and exact height congruences for (4,5,5,N)."""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, lcm

from sympy import divisors, factorint, legendre_symbol, mobius, totient

from verify_golden_four_endpoints import prefix_frames, sqrt_upper
from verify_golden_four_profiles import coefficient, frame, signs


def root_mean(n, a, power):
    common = gcd(power, n)
    n, a = n // common, a * power // common
    phi = int(totient(n))
    rational = F(int(mobius(n)), phi)
    radical = 0
    if n % 5 == 0 and n % 25 != 0:
        radical = F(int(mobius(n // 5)) * int(legendre_symbol(a * (n // 5), 5)), phi)
    return rational, radical


def check_third_moment():
    for n in divisors(180):
        for a in range(1, n + 1):
            if gcd(n, a) != 1:
                continue
            rational, radical = root_mean(n, a, 1)
            b2, b3 = (root_mean(n, a, i)[1] for i in (2, 3))
            linear = 3 * rational + 14 * radical + 3 * b2 + 2 * b3
            assert 3 + linear >= 0 and 3 - linear / 6 >= 0


def multiply(x, y, m):
    # Coefficients in the integral basis (1, phi), phi^2=phi+1.
    a, b = x
    c, d = y
    return ((a*c + b*d) % m, (a*d + b*c + b*d) % m)


def unit_power(k, m):
    result, base = (1, 0), (1, 1)
    while k:
        if k % 2:
            result = multiply(result, base, m)
        base = multiply(base, base, m)
        k //= 2
    return result


def add_classes(period, values, new_period, new_values):
    common = gcd(period, new_period)
    quotient = new_period // common
    inverse = pow(period // common, -1, quotient)
    by_residue = defaultdict(list)
    for y in new_values:
        by_residue[y % common].append(y)
    return (lcm(period, new_period),
            {x + period * (((y-x)//common * inverse) % quotient)
             for x in values for y in by_residue[x % common]})


def heights(groups, h, v, Q, residue, N, j, parity):
    E, five_sum, H = [group[1] for group in groups]
    s = F(7, 20) - F(1, N)
    square = 1 / (5*s*Q)
    B = F(isqrt(square.numerator), isqrt(square.denominator))
    assert B**2 == square
    den = lcm(B.denominator, *(x.denominator for x in h))
    num = int(den * B)
    hs = [int(den*x) for x in h]
    modulus = den * lcm(20, N, s.denominator, 2*Q)
    conditions = []
    for p, exponent in factorint(modulus).items():
        m, period, valid = 1, 1, [0]
        for _ in range(exponent):
            m *= p
            integral, mod4, mod5, modN, modS, modQ, modp = (
                gcd(m, a*den) for a in (1, 4, 5, N, s.denominator, 2*Q, p))
            target = den * Q * (residue + parity)
            assert target.denominator == 1
            jump = unit_power(period, m)
            value, factor = jump, 1
            while value != (1, 0):
                value = multiply(value, jump, m)
                factor += 1
            lifted = []
            for k in valid:
                value = unit_power(k, m)
                for step in range(factor):
                    a, b = value
                    # x+y*phi = den*alpha; sqrt(5) = -1+2*phi.
                    x, y = num*(-a+2*b), num*(2*a+b)
                    trace = 2*x+y
                    good = ((trace-target) % modQ == 0 and
                            s.numerator*trace % modS == 0)
                    if good:
                        for hi, vi, e, five, n in zip(hs, v, E, five_sum, H):
                            d0, d1, P = hi+vi*x, vi*y, 2*hi+vi*trace
                            if (d0 % integral or d1 % integral or
                                (P + ((2-j)*e+j*n)*den) % mod4 or
                                (P-five*den) % mod5 or
                                (P + (-2*n + (N//4)*j*(e-n))*den) % modN or
                                (p>2 and N%p==0 and ((d0-n*den)%modp or d1%modp)) or
                                (p==2 and j==1 and ((d0-e*den)%modp or d1%modp))):
                                good = False
                                break
                    if good:
                        lifted.append(k + step*period)
                    value = multiply(value, jump, m)
            valid = lifted
            period *= factor
            if not valid:
                return None
        if len(valid) < period:
            conditions.append((period, valid))

    period, values = 1, {0}
    for new_period, new_values in sorted(conditions, key=lambda c: F(len(c[1]), c[0])):
        period, values = add_classes(period, values, new_period, new_values)
        if not values:
            return None
    assert period % 2 == 0
    return (min(values), tuple(sorted({x % 2 for x in values})))


def run():
    check_third_moment()
    observed = set()
    frames = prefix_frames((4, 5, 5), 6500, (1, 5), True)
    assert sum(map(len, frames.values())) == 90
    for (N, Q, residue), rows in sorted(frames.items()):
        fs = (4, 5, N)
        s = F(7, 20) - F(1, N)
        lower_D = max(F(3500), N*N*(s-F(1, 3500)))
        a = s - 2/lower_D
        upper = sqrt_upper(F(5))*(1-2*a*a)
        for groups, h, v in rows:
            # Rational five-pairs and 5-primary N were excluded in the local argument.
            assert groups[1][0] in (1, 5)
            if groups[1][0] == 1 or N%5 == 0:
                continue
            E, _, H = [group[1] for group in groups]
            viable = []
            for nu in set(signs(groups, fs, h, v, Q, residue, s)):
                L, M = frame.dot(E, nu), frame.dot(H, nu)
                lower = a*abs(1+4*frame.dot(h,nu)) - 8*abs(frame.dot(v,nu))*sqrt_upper(1/(Q*lower_D))
                projection = 2*(F(L,4)**2 + F(M,N)**2)
                if lower > upper or projection > 1 or (projection == 1 and 2*(F(L,16)+F(M,N*N)) != s):
                    continue
                assert N % 2 == 0
                viable.append((nu, L))
            for j in (-1, 0, 1, 2):
                if j == 1 and N % 8 != 4:
                    continue
                if j == 0 and N > 655:
                    assert 4*(2+sqrt_upper(F(10*(4*N-6)))) < N
                    assert all(L == 2 for _, L in viable)
                    continue
                for parity in (0, 1):
                    selected = []
                    for nu, L in viable:
                        if j in (-1, 2) and L != 0:
                            continue
                        if any(nu[k]<0 and coefficient(i,i,k,groups,fs,h,v,Q,s,residue+parity)%2
                               for k in range(6) for i in range(6)):
                            continue
                        selected.append(nu)
                    if not selected:
                        continue
                    result = heights(groups,h,v,Q,residue,N,j,parity)
                    if result is None:
                        continue
                    observed.add((N, Q, residue, j, parity, *result))
                    coordinate = 8 if N == 3844 else 1
                    i = v.index(coordinate)
                    intercept = coefficient(i,i,i,groups,fs,h,v,Q,s,residue)-residue*coordinate**3
                    if N == 64:
                        assert intercept < 1
                        assert all(frame.dot(h,nu) >= F(92,107) and abs(frame.dot(v,nu))<=15 for nu in selected)
                    else:
                        assert intercept < 10
    assert observed == {
        (16,23,F(294,529),0,0,18,(0,)),
        (64,107,F(319,11449),0,1,9,(1,)),
        (64,107,F(319,11449),2,1,9,(1,)),
        (64,107,F(11130,11449),0,0,27,(1,)),
        (3844,6722,F(4738420,11296321),1,0,1260,(0,)),
        (3844,6722,F(6557901,11296321),1,1,420,(0,)),
    }
    print("90 short frames checked. Six local classes at N=16,64,3844 meet the cubic obstruction.")


if __name__ == "__main__":
    run()
