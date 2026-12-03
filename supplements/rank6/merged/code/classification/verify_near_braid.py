"""Exact check of the self-braid spectrum of U in modular datum B18-02829."""
from pathlib import Path
from runpy import run_path

parent = Path(__file__).resolve().parent
base = next(p / "verify_near40.py" for p in [parent, parent.parent]
            if (p / "verify_near40.py").is_file())
data = run_path(str(base))
S, theta, fusion, den = (data[k] for k in ("S", "twist", "fusion", "DEN"))
add_root_term, mul, reduce = (data[k] for k in ("add_root_term", "mul", "cyclotomic_reduce"))
rank, U = len(S), 4
expected = {0: 15, 2: -3, 3: 3, **dict.fromkeys(range(6, 12), -10),
            **dict.fromkeys(range(12, 18), 10)}
assert {k: n for k, n in enumerate(fusion[U][U]) if n} == dict.fromkeys(expected, 1)
for k, exponent in expected.items():
    coeff = [0] * 30
    for a in range(rank):
        for b in range(rank):
            n = fusion[a][b][U]
            v, w = mul(S[k][a], S[0][b])
            add_root_term(coeff, (n*v, n*w), theta[k] + 2*(theta[a]-theta[b]))
    add_root_term(coeff, (-den**2, 0), exponent)
    assert not any(reduce(coeff)), (k, exponent)
print("Verified the five self-braid eigenvalues with multiplicities 1,1,1,6,6.")

# Scale the five orbit-sum basis vectors by their coordinates in v.
# The compressed half twist in this basis has entries in Z[z]/M.
def cycl(values):
    poly = [0]*30
    for exponent, coeff in enumerate(values):
        poly[exponent % 30] += coeff
    return tuple(reduce(poly))

def root(exponent):
    return cycl([0]*(exponent % 30) + [1])

def plus(*terms):
    return tuple(map(sum, zip(*terms)))

def scale(n, term):
    return tuple(n*c for c in term)

def times(*terms):
    result = root(0)
    for term in terms:
        poly = [0]*15
        for i, u in enumerate(result):
            for j, v in enumerate(term):
                poly[i+j] += u*v
        result = cycl(poly)
    return result

one = root(0)
sqrt5 = plus(root(6), root(24), scale(-1, root(12)), scale(-1, root(18)))
d = plus(scale(20, one), scale(9, sqrt5))
edge = plus(scale(2, one), scale(8, d))
q = [one, edge, edge, scale(12, d), scale(12, d)]
assert plus(*q) == times(d, d)
exponents = [15, -3, 3, -10, 10]
a = list(map(root, exponents))
ai = [root(-k) for k in exponents]
t = [plus(u, scale(-1, v)) for u, v in zip(a, ai)]
weights = [plus(one, d), one, one, one, one]
L = plus(*(times(x, x, y) for x, y in zip(t, q)))
B = times(d, plus(d, one))
M = times(B, L)
assert any(M)
N = [[plus(scale(-int(i==j), M), times(L, weights[i], weights[j], q[j]),
           scale(2, times(B, t[i], t[j], q[j]))) for j in range(5)] for i in range(5)]
for i in range(5):
    for j in range(5):
        assert plus(*(times(N[i][k], N[k][j]) for k in range(5))) == scale(i==j, times(M, M))
        assert plus(*(times(N[i][k], a[k], N[k][j]) for k in range(5))) == times(M, ai[i], N[i][j], ai[j])
print("Verified H^2=I and H A H=A^-1 H A^-1 for the exact recoupling matrix.")
