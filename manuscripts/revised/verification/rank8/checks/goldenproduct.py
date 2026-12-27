"""The last rational length in the golden field. All upper bounds are
rational inequalities. A list of trial divisors speeds up factorization.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import isqrt, lcm, prod
from subprocess import run as execute, PIPE

from golden import chars, tr, data
from goldenframes import frames, K
from pumidproduct import ceiling_root, coordinates, excess, norm_four
from pustatic import primes

KM = 10**23
TM = 10**81


def bounds(f, z, parity, C, F):
    V, P, I = coordinates(F)
    x = P[0][0]
    H = [y/x for y in P[0]]
    G = [[x*P[i][j]-P[0][i]*P[0][j] for j in range(8)] for i in range(8)]
    B = {i: lcm(*(v.denominator for v in (G[i][i], x, 2*P[0][i], P[i][i]))) for i in I}
    assert Q(1, 10) <= x <= Q(34, 100) and len(I) >= 3
    assert all(Q(32, 1000) < abs(H[i]) < Q(217, 100) and 0 < G[i][i] and B[i] <= 4900 for i in I)

    def ordinary(i):
        # For each possible minimizing direction, any subset giving the
        # two claimed bounds suffices. Use Z^2 throughout.
        A = {}
        for j in I:
            v = G[i][i]*G[j][j]-G[i][j]**2
            assert v >= 0
            A[j] = (v/(5*G[i][i]), 1) if v else (Q(1, B[j]), 0)
        for r in range(3, len(I)+1):
            for J in combinations(I, r):
                m = sum(A[j][1] for j in J)
                if r+m <= 4:
                    continue
                Z2 = excess(V, J)**4*prod(9/(H[j]**2*A[j][0]) for j in J)
                if Z2 >= 10**(23*(r+m-4)):
                    continue
                k = ceiling_root(Z2, r+m-4)
                if k < 10**23 and Z2*k**(r-m)*x**(2*r-4) < 10**(45*(r-2)):
                    return True
        return False

    if len(I) > 4 or any(G[i][i]*G[j][j] != G[i][j]**2 for i, j in combinations(I, 2)):
        assert all(ordinary(i) for i in I)
        return 0

    # All the linear parts for I are parallel.
    M = lcm(x.denominator**2, z[1])
    assert M <= 19600 and not norm_four(5, f, C, x, 5 if parity else 1)
    E = excess(V, I)
    if len(I) == 4:
        Z2 = E**4*prod(9*B[i]/H[i]**2 for i in I)
        assert M*M*Z2 < 10**22 and Z2*(10**11*x)**4 < 10**60
        return 4

    assert len(I) == 3 and x > Q(21, 100)
    j = next(i for i in range(1, 8) if not H[i])
    p = P[j][j]
    assert p in (Q(1, 2), 1) and all(not G[i][j] for i in I)
    Z2 = E**4*prod(9*p/(H[i]**2*G[i][i]) for i in I)
    assert lcm(z[1], x.denominator, 2) <= 140
    assert Z2 < 62100000**2
    assert Z2*10**66*x*x < TM
    return 3


def verified(values=None):
    # Only the primes themselves are supplied. Prove primality and later
    # verify exact division, including the final cofactor, for every n.
    p = list(map(int, (TRIAL if values is None else values).split()))
    assert p == sorted(set(p))
    script = "default(nbthreads,1); v = "+str(p)+"; print(vecmin(apply(isprime,v)))\n"
    ans = execute(["gp", "-fq", "-s", "128M"], input=script, text=True,
                  stdout=PIPE, stderr=PIPE, check=True)
    assert not ans.stderr and ans.stdout.strip() == "1"
    return p


def divisor_test(keys):
    trial = verified()
    assert tr(195) > TM

    @cache
    def divisors(n, b):
        y = b*chars(n)[0]
        L = [1]
        for p in sorted(set(trial) | set(primes(b))):
            if y % p:
                continue
            old = L.copy()
            h = 1
            while not y % p:
                y //= p
                h *= p
                L.extend(t*h for t in old)
            if y == 1:
                break
        assert y == 1
        return L

    hits = []
    for f, z, j, C in sorted(keys):
        m, a = z
        w = data(z)[0]
        x = 1-sum(Q(1, d) for d in f)-w
        g, b = x.numerator, x.denominator
        for n in range(3, 195, 3):
            if n % 2 != j or n <= m or b*chars(n)[0] < g*K-b:
                continue
            for d in divisors(n, b):
                if (d+b) % g:
                    continue
                k = (d+b)//g
                if k < K or k >= KM or k % C or C*isqrt(k//C)**2 != k:
                    continue
                hits.append((f, z, n, k))
    assert not hits
    print("  trials with integral scale and correct square class", hits)


def run():
    V = frames()
    cnt = Counter(bounds(*r) for r in V)
    keys = {r[:-1] for r in V}
    print("Golden field, product test, ordinary, four and three parallel, index lists",
          cnt[0], cnt[4], cnt[3], len(keys))
    divisor_test(keys)


TRIAL = """
2 3 5 7 13 17 23 37 41 43 47 53 61 67 73 83 89 97 103 107 109 113 127 137 149 167 173 197 227 233
241 257 263 281 293 307 317 347 353 383 401 409 421 557 601 661 769 797 829 881 953 967 1087 1097
1103 1249 1427 1597 1601 2161 2207 2221 2269 2417 2521 2789 3001 3041 3167 3529 4373 4481 4513 4969
5281 5417 6263 6841 8513 8641 14503 16561 18077 19441 19801 20641 26449 28657 29717 38933 54833
59369 63443 66529 86461 90481 97787 103681 108289 109441 135721 141961 162563 275449 474541 514229
518101 570601 900241 1435097 1461601 2191261 5662847 6168709 6376021 6803327 11128427 15917507
29134601 35239681 39639893 55945741 65740583 97639037 102193207 142017737 152204449 212067587
230686501 261399601 433494437 528295667 555003497 764940961 805134061 1043766587 1270083883
1297027681 1828620361 2710260697 2971215073 3821263937 5639710969 8288823481 10745088481
10749957121 10783342081 12280217041 18546805133 19073614849 39589685693 66265118449 177962167367
186812208641 229602768949 347502052673 3020733700601 4531100550901 6782976947987 11862575248703
23735900452321 87129547172401 1114769954367361 1459000305513721 13373763765986881 68541957733949701
94491842183551489 859886421593527043 955921950316735037 5741461760879844361 7175323114950564593
115561578124838522881 115613939510481515041 14297347971975757800833
"""


if __name__ == "__main__":
    run()
