"""Golden field with a five, H at least 10^8. The local column forces
a sum of two Fibonacci/Lucas ratios. Check its short and long ranges.
"""
from bisect import bisect_left
from fractions import Fraction as Q
from functools import cache
from math import lcm, prod
from subprocess import run as execute, PIPE

from golden import chars, root, tr, unit
from goldenprefix import ratios
from goldenwindow import coarse, N
from puquadratic import sf
from pustatic import primes

TOL = Q(1, 10**9)
SQ = root(Q(5))


def avoids(v, r):
    """Closed radius r about v, with the error for two ratios added."""
    j = bisect_left(ratios(), v-r-TOL)
    return j == len(ratios()) or ratios()[j] > v+r+TOL


def records():
    even, odd = set(), set()
    for f, W, b in coarse(True):
        x = 1-sum(Q(1, i) for i in f)
        J = [z for z in f if z % 5 == 0 and z != 5]
        m = sf(prod(f)*prod(abs(d) for z, h, d in W)) == 5
        if not m:
            if f.count(5) == 1 and len(J) == 1 and J[0]//5 % 5 == 4:
                even.add((x+Q(1, 5)-Q(2, J[0]))/2)
            continue
        if J:
            if f.count(5) == 2:
                assert sorted(i//5 % 5 for i in J) != [1, 4]
            else:
                assert len(J) < 3
            continue

        odd.add((f, x))

    assert all(avoids(2*SQ*s, Q(1, 10**6)) for s in even)
    assert all(set(primes(prod(f))) <= {2, 3, 5, 7, 11, 13, 17} and x.denominator % 5 == 0 and x.denominator % 1331 for f, x in odd)
    print("Golden field with a five, even m masses", sorted(even))
    print("  length lists at odd m", len(odd))
    return sorted(odd)


def long_odd(f, x):
    if any(prod(f) % p == 0 for p in (3, 7, 13, 17)):
        return
    # Compare to 2 sqrt(5) x/(1+q phi^(-h)/sqrt(5)) for odd h <= 79.
    for q in (5*2**i*11**j for i in range(5) for j in range(3 if not prod(f) % 11 else 1)):
        for h in range(1, 80, 2):
            v = 2*SQ*x/(1+q*(2/(1+SQ))**h/SQ)
            assert avoids(v, Q(1, 10**6))
    assert avoids(2*SQ*x, Q(1, 10**6))


def mixed():
    # n=2c and m=c, c odd. Only the residue modulo L_c is needed.
    tested = 0
    for c in range(37, 145, 2):
        h, F = unit(c)
        L = 2*h+F
        for i in range(0, 2*c+1, 2):
            if i > 10 and (2*c) % (2*i) != i:
                continue
            x = chars(i)[0]
            while not x % 2:
                x //= 2
            for v in range(6):
                for e in range(3):
                    q = 5*2**v*11**e*x
                    tested += 1
                    assert 484*(2*q+5*F) % L
    print("  mixed parity congruences", tested)


def short(R):
    P = list(map(int, TRIAL.split()))
    assert P == sorted(set(P))
    script = "v = "+str(P)+"; print(vecmin(apply(isprime,v)))\n"
    ans = execute(["gp", "-fq"], input=script, stdout=PIPE, stderr=PIPE, text=True, check=True)
    assert not ans.stderr and ans.stdout.strip() == "1"

    @cache
    def divisors(n, d):
        y = chars(n)[0]*d
        out = [1]
        for p in P:
            if y % p:
                continue
            old = out.copy()
            h = 1
            while not y % p:
                y //= p
                h *= p
                out.extend(t*h for t in old)
        assert y == 1
        return out

    high, hits = 0, []
    for f, x in R:
        g, b = x.numerator, x.denominator
        L = lcm(*f)
        for n in range(2, 73, 2):
            hn, j = tr(n), chars(n)[0]
            for h in divisors(n, b//5):
                if not h % 5:
                    continue
                q = 5*h
                z = b*j//q
                for m in range(1, n, 2):
                    M = chars(m)[0]
                    V = z+b*M
                    if V % g:
                        continue
                    a = V//g
                    if a <= M or not a % 5 or not a % 3 or not a % 7 or a*q % L:
                        continue
                    t = tr(m)
                    if a*(t+2) < N*M:
                        continue
                    high += 1
                    if (j*(hn-2)+q*M*(t-2)) % (a*q):
                        continue
                    hits.append((f, n, m, q, a))
                    assert avoids(Q(10*unit(n)[1], q*a), 0)
    print("  short index trials, survivors of the unit coefficient", high, hits)


def run():
    R = records()
    for f, x in R:
        long_odd(f, x)
    mixed()
    short(R)


TRIAL = """
2 3 5 7 11 13 17 23 41 43 47 67 83 103 107 127 241 263 281 307 347 401 769 881 967 1087 1103 1427
1601 2161 2207 2521 3041 3167 4481 4969 14503 20641 63443 90481 103681 275449 570601 11128427
29134601 102193207 261399601 1270083883 10745088481 10749957121 12317523121 186812208641
3020733700601 23230657239121
"""
if __name__ == "__main__":
    run()
