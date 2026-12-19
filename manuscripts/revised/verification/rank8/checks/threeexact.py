"""The remaining short ranges in the two orders at three."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import isqrt


def squarefree(m):
    for i in range(2, isqrt(m) + 1):
        while m % (i*i) == 0:
            m //= i*i
        if i*i > m:
            break
    return m


def split():
    seen = set()
    for v in range(5, 2502):
        d = squarefree(v*v - 4)
        c = d if d % 4 == 1 else 4*d
        if c in seen or c % 3 != 1 or c >= 2500:
            continue
        seen.add(c)
        T = [2, v]
        while T[-1] <= 600**4 + 1:
            T.append(v*T[-1] - T[-2])
        B = [1, squarefree(v + 2)]
        C = [isqrt((t + 2)//B[j % 2]) for j, t in enumerate(T)]
        for h in (12, 21, 30):
            L = F(3, h*h) + F(2, 9) + (F(2, 3) - F(2, h))**2/2
            for g in range(h+9, 300, 9):
                if 4*g*g <= c*h*h:
                    continue
                t = F(1, g)
                Q = -3 + 4*t + 2*(1-t)**2/(1-L)
                if Q > t and (Q-t)**2 > 7*t*(1-t):
                    continue
                for n in range(2, len(T)-1):
                    D = h*C[n]
                    if D*D*B[n % 2] % c:
                        continue
                    for e in range(n):
                        k = g*C[e]
                        if k % D or (k//D * B[e % 2]) % B[n % 2]:
                            continue
                        a = (k//D)**2 * B[e % 2] // B[n % 2]
                        if a*a + 1 < a*T[n-e]:
                            yield c, v, h, g, n, e, D, k


def ramified():
    T = [2, 4]
    for _ in range(20):
        T.append(4*T[-1] - T[-2])
    C = [isqrt((t + 2)//(6 if i % 2 else 1)) for i, t in enumerate(T)]
    # Coordinates of (-u)^h on 1, sqrt(3).
    p = [(-1)**h*T[h]//2 for h in range(21)]
    q = [(-1)**h*(T[h+1]-2*T[h])//6 for h in range(21)]
    assert T[11] > 1500002
    for a in range(1, 11):
        for r in range(1, 11):
            if q[r] == q[a]:
                continue
            L = F(q[a+r], q[r]-q[a]) + 1
            if L.denominator != 1 or not 2 < L < 1000 or L % 6 != 4:
                continue
            L = int(L)
            if (L-1)*(p[r]-p[a]) == p[a+r]-1:
                yield 3*L, a, r, T, C


def signed(E, T, C):
    L = E//3
    # Multiply the reciprocal sum by L.
    stat = [f for f in range(2, L+1) if L % f == 0]
    mov = [(i, k, C[i]*(L//k)) for i in range(1, 10, 2)
           if 6*(T[i+1]-2) <= E*E for k in stat
           if k % 2 == 0 and L % (2*k) == 0 and 3*C[i] < 2*k]
    for i, k, w in mov:
        if i == 1:
            continue
        for j, l, z in [(0, 0, 0)] + [x for x in mov if x[0] <= i]:
            if any((w*(T[m*i]-2) + z*(T[m*j]-2)) % L for m in (1, 2)):
                continue
            for fs in combinations_with_replacement(stat, 1 if j else 3):
                if 3*(w+z+sum(L//f for f in fs)) == 2*(L-1):
                    yield E, (i, k), (j, l), fs


def run():
    print("Two orders at three")
    print("  split", list(split()))
    rows = list(ramified())
    print("  rational E, exponents", [(E,a,r) for E,a,r,T,C in rows])
    print("  signed spectra", [x for E,a,r,T,C in rows for x in signed(E,T,C)])


if __name__ == "__main__":
    run()
