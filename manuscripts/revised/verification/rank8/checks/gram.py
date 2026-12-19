"""Realize the two ternary Gram matrices in the standard cubic lattice.

Rows of the input change-of-basis matrices are provided as certificates.
The calculation checks that they are unimodular. All signed embeddings of
the short vectors are tested, with only coordinate permutations removed.
"""

from fractions import Fraction as Q
from itertools import product
from math import prod, isqrt


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def transpose(A):
    return list(zip(*A))


def mul(A, B):
    return [[dot(a,b) for b in transpose(B)] for a in A]


def inverse(A):
    n = len(A)
    R = [list(map(Q, row)) + [Q(i == j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        k = next(j for j in range(i,n) if R[j][i])
        R[k], R[i] = R[i], R[k]
        R[i] = [x/R[i][i] for x in R[i]]
        for j in range(n):
            if i != j:
                R[j] = [x-R[j][i]*y for x,y in zip(R[j],R[i])]
    return [row[n:] for row in R]


def sqrtint(n):
    x = isqrt(n)
    assert x*x == n
    return x


def gram(lam, A):
    G = [[0]*3 for _ in A]
    for i in range(3):
        j,k = (i+1)%3, (i+2)%3
        rad = sqrtint(prod(a*a-1 for a in A))
        a = A[i]
        v = (A[j]*A[k]-1+Q((lam-a)*rad, a*a-1))/2
        assert v.denominator == 1
        G[i][i] = int(v)
        G[j][k] = G[k][j] = (lam*a-1)//2
    return G


def sphere(n):
    r = isqrt(n)
    return [v for v in product(range(-r,r+1),repeat=3) if dot(v,v)==n]


def embeddings(G, U):
    H = mul(mul(U,G),transpose(U))
    V = inverse(U)
    assert all(x.denominator == 1 for row in V for x in row)
    rows = [sphere(H[i][i]) for i in range(3)]
    seen = set()
    for a,b,c in product(*rows):
        if dot(a,b)!=H[0][1] or dot(b,c)!=H[1][2] or dot(a,c)!=H[0][2]:
            continue
        Y = mul(V,[a,b,c])
        if min(map(min,Y)) < 0:
            continue
        cols = tuple(sorted(transpose(Y)))
        if cols not in seen:
            seen.add(cols)
            yield transpose(cols)


def square(x, s):
    out = [0]*4
    for i,j in product(range(4),repeat=2):
        # sqrt(s_i)*sqrt(s_j) = k*sqrt(s_{i xor j}); s_0=1
        k = sqrtint(s[i]*s[j]//s[i^j])
        out[i^j] += k*x[i]*x[j]
    return out


def verify(lam, A, s, U):
    G = gram(lam,A)
    # Coefficients of the Y_i in the radical basis
    v = [sqrtint((a*a-1)//d) for a,d in zip(A,s)]
    D = [[0]*4 for _ in A]
    for i in range(3):
        j,k = (i+1)%3, (i+2)%3
        D[i][0] = Q(A[j]*A[k]-1,2)
        D[i][1+i] = Q(v[j]*v[k]*sqrtint(prod(s)),2*s[i])
        D[i][1+j] = Q(v[j]*A[k],2)
        D[i][1+k] = Q(v[k]*A[j],2)
    s = [1] + s
    total, valid = 0, 0
    for Y in embeddings(G,U):
        total += 1
        W = mul(inverse(Y),D)
        B = [[1,0,0,0]]+W
        N = mul([square(x,s) for x in W],inverse(B))
        if any(row[0] != 1 or any(y<0 or y%2 for y in row[1:]) for row in N):
            continue
        if any(row == [1,1,0,0] for row in W):
            continue  # 1+sqrt(2) gives the excluded proper subring
        valid += 1
        # Rational lower bounds on the three principal dimensions
        assert all(x>=0 for row in W for x in row)
        lo = [dot(row,[Q(isqrt(d*10**12),10**6) for d in s]) for row in W]
        if lam == 169:
            assert any(x>50 and N[j][j+1]==0 for j,x in enumerate(lo))
        else:
            assert any(x>3000 and 50*N[j][j+1]<3*x for j,x in enumerate(lo))
    print(f"Gram at {lam}: {total} embeddings, {valid} pass both tests, "
          "all pass the small diagonal bound")


def run():
    verify(169,[577,197,199],[2,22,11],
           [[-3,3,-2],[-3,4,-3],[-5,-27,29]])
    verify(18721,[19601,27379,51841],[2,10,5],
           [[51,-48,-44],[-3,10,-11],[182,-175,-150]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
