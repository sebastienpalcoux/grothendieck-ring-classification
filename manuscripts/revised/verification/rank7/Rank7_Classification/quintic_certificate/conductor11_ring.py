"""Recover the D12 local-module ring by exact character inversion."""
import json
from pathlib import Path
from sys import argv
from quint11 import ONE, basis, mul, sm

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

# At zeta=exp(2*pi*i/11), b_i=2cos(2*pi*2^i/11).
w = sm(-1, basis[3])
a = [w, basis[1], sm(-1, basis[2]), basis[0], sm(-1, basis[4]), ONE, ONE]


def trace(x):
    return -sum(x)


def conjugate(x):
    return x[0], -x[1]


def quadratic_product(x, y):
    # Represent a+b*sqrt(-11) by (a,b); denominators are handled separately.
    return x[0]*y[0] - 11*x[1]*y[1], x[0]*y[1] + x[1]*y[0]


def tensor():
    from quint11 import inverse
    # The norm of w is +1.  Each pair below represents 2*chi(X).
    iw = inverse(w)
    twice_row = [(2,0)] + [(-trace(mul(w,x)),0) for x in a[1:5]] + [(-1,1),(-1,-1)]
    N = [[[0]*7 for _ in a] for _ in a]
    for i in range(7):
        for j in range(7):
            for k in range(7):
                real = trace(mul(mul(a[i],a[j]),mul(a[k],iw)))
                imag = quadratic_product(quadratic_product(twice_row[i], twice_row[j]),
                                         conjugate(twice_row[k]))[0]
                coeff, rem = divmod(4*real + imag, 44)
                assert not rem and coeff >= 0
                N[i][j][k] = coeff
    dual = [0,1,2,3,4,6,5]
    for i in range(7):
        assert N[0][i] == [int(i == k) for k in range(7)]
        assert all(N[i][j][0] == int(j == dual[i]) for j in range(7))
        for j in range(7):
            for k in range(7):
                for t in range(7):
                    assert sum(N[i][j][l]*N[l][k][t] for l in range(7)) == sum(
                        N[j][k][l]*N[i][l][t] for l in range(7))
    # Check the short presentation in the order used in the manuscript.
    from collections import Counter
    def check_product(i, j, summands):
        counts = Counter(summands)
        assert N[i][j] == [counts[k] for k in range(7)]
    for i in range(5):
        for j in range(5):
            terms = []
            for k in range(abs(i-j), i+j+1):
                terms.extend([5,6] if k == 5 else [min(k,10-k)])
            check_product(i,j,terms)
        for eps in (5,6):
            check_product(i,eps,[*range(5-i,5), eps if i%2 == 0 else 11-eps])
    check_product(5,6,[0,2,4])
    for eps in (5,6):
        check_product(eps,eps,[1,3,11-eps])
    return dict(labels=["A0","A1","A2","A3","A4","P+","P-"], duality=dual, N=N)


if __name__ == "__main__":
    p = Path(__file__).with_name("conductor11_ring.json")
    data = tensor()
    if "--save" in argv:
        p.write_text(json.dumps(data, separators=(",", ":"))+"\n")
    else:
        assert data == json.loads(p.read_text())
    print("The conductor-11 tensor, duality and associativity are verified.")
