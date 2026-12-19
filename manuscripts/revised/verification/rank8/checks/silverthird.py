"""Change of Morita partner at index 8+5*sqrt(2)."""
from collections import Counter
from itertools import product
from math import isqrt
from pathlib import Path
from subprocess import run as execute, DEVNULL, PIPE
from pusilverend import coefficients, silver_record

I = range(8)
R = silver_record(5)
C = tuple(map(int, coefficients(R)))
U = [[int(i == j)+C[384+8*i+j] for j in I] for i in I]
G = [[sum(x*y for x, y in zip(u, v)) for v in U] for u in U]
x = U[0]
y = [a-b for a, b in zip(G[0], x)]
H = [[G[i][j]-x[i]*x[j]-y[i]*y[j] for j in I] for i in I]


def dim(v):
    a, b = R[5][:2]
    X = sum(i*j for i, j in zip(a, v))
    Y = sum(i*j for i, j in zip(b, v))
    t, u = 8*X-10*Y, 8*Y-5*X
    if t % 14 or u % 14:
        return None
    t, u = t//14, u//14
    h = t*t-2*u*u
    if not h or (560*t-784*u) % h or (392*t-560*u) % h:
        return None
    return (t, u)


def columns(M, sub, inverse, scale):
    """A column v lies in im(M). Its restriction w satisfies w' B^-1 w <= 1."""
    J = range(len(sub))
    assert all(sum(M[i][k]*inverse[z][w] for z, k in enumerate(sub)) ==
               scale*(i == j) for i in sub for w, j in enumerate(sub))
    assert all(M[2][i] == M[3][i] and M[7][i] == M[2][i]+M[6][i]-M[0][i]
               for i in I)
    if M is H:
        assert not any(H[0])
    for w in product(*(range(1+isqrt(M[j][j])) for j in sub)):
        if not any(w):
            continue
        if sum(w[i]*w[j]*inverse[i][j] for i in J for j in J) > scale:
            continue
        d, a, b, c, e, f = w if M is U else (0,)+w
        v = d, a, b, b, c, e, f, b+f-d
        if min(v) >= 0 and (M is U or dim(v)):
            yield v


def psd(A):
    # Congruence elimination on a symmetric integer matrix.
    for k in reversed(range(1, len(A))):
        b = A[k][k]
        if b < 0 or (not b and any(A[k])):
            return False
        if b:
            A = [[b*A[i][j]-A[k][i]*A[k][j] for j in range(k)]
                 for i in range(k)]
        else:
            A = [row[:k] for row in A[:k]]
    return A[0][0] >= 0


def factorizations(M, pool):
    """Take all columns at a pivot in order, repeating when possible."""
    if not any(M[i][i] for i in I):
        if not any(any(row) for row in M):
            yield ()
        return
    good = [w for w in pool if all(w[i]*w[j] <= M[i][j] for i in I for j in I)
            and psd([[M[i][j]-w[i]*w[j] for i in I] for j in I])]
    if not good:
        return
    k = next(i for i in I if M[i][i])
    for v in good:
        if v[k]:
            B = [[M[i][j]-v[i]*v[j] for j in I] for i in I]
            rest = [w for w in good if w >= v or not w[k]]
            for a in factorizations(B, rest):
                yield (v,)+a


def gram():
    P = [1, 2, 4, 5, 6]
    iU = [[8,0,0,2,2,-4],[0,3,1,-1,-1,0],[0,1,3,-1,-1,0],
          [2,-1,-1,3,1,-2],[2,-1,-1,1,3,-2],[-4,0,0,-2,-2,4]]
    iH = [[23,13,-13,-13,4],[13,15,-7,-7,-4],[-13,-7,31,23,-36],
          [-13,-7,23,31,-36],[4,-4,-36,-36,64]]
    L = list(columns(U, [0]+P, iU, 4))
    A = list(factorizations(U, L))
    assert Counter(map(len, A)) == {6: 2, 7: 4}
    print("  Right modules, columns and ranks", len(L), sorted(map(len, A)))
    assert dim(x) == (1, 0) and dim(y) == (7, 5)
    V = list(columns(H, P, iH, 32))
    B = list(factorizations(H, V))
    def star(v):
        return v[:2]+(v[3],v[2],v[5],v[4])+v[6:]
    keep = [b for b in B if sorted(map(star, b)) == sorted(b)]
    dims = Counter(tuple(sorted(map(dim, a))) for a in keep)
    assert dims == {tuple(sorted([(4,2),(4,2),(11,8),(4,3),(5,3),(6,5)])): 1,
                    tuple(sorted([(5,4),(5,4),(11,8),(3,1),(5,3),(5,3)])): 2}
    print("  Bimodules, columns, factorizations and stable lists", len(V), len(B), len(keep))
    print("  Remaining dimensions", sorted(dims.items()))


def run():
    path = Path(__file__)
    proc = execute(["gp", "-fq", "-s", "384M", str(path.with_name("silverpair.gp")),
                    str(path.with_suffix(".gp"))], stdin=DEVNULL,
                   stdout=PIPE, stderr=PIPE, text=True, check=True)
    assert not proc.stderr, proc.stderr
    assert proc.stdout.splitlines()[-3:] == ["S1 S5 ok"]+[
        "Coassociativity on both root lines"]*2
    print("S3: coassociativity with both trivalent columns")
    gram()


if __name__ == "__main__":
    run()
