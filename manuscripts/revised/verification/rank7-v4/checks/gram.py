"""Short integer row systems in six variables for the rank-seven checks."""
from fractions import Fraction as Q
from itertools import product
from common import dot
from math import isqrt


def sphere(n, size):
    if size==0:
        if n==0:
            yield ()
        return
    for a in range(-isqrt(n),isqrt(n)+1):
        for tail in sphere(n-a*a, size-1):
            yield (a,)+tail


def row_systems(target, size=6):
    """Integer rows of a given Gram matrix, modulo signed column permutations."""
    G = [list(row) for row in target]
    r = range(len(G))
    operations = []
    # A unimodular size reduction, undone on the output. Trace decreases.
    while True:
        for i,j in product(r,repeat=2):
            if i!=j and 2*abs(G[i][j])>G[j][j]:
                break
        else:
            break
        q = round(Q(G[i][j],G[j][j]))
        G[i] = [a-q*b for a,b in zip(G[i],G[j])]
        for row in G:
            row[i] -= q*row[j]
        operations.append((i,j,q))
    indices = sorted(r,key=lambda i:G[i][i])
    H = [None for _ in r]
    def extend(k):
        if k==len(G):
            Y = H[:]
            for i,j,q in reversed(operations):
                Y[i] = tuple(a+q*b for a,b in zip(Y[i],Y[j]))
            assert all(dot(Y[i],Y[j])==target[i][j] for i,j in product(r,repeat=2))
            yield tuple(Y)
            return
        i = indices[k]
        seen = set()
        for row in sphere(G[i][i],size):
            if any(dot(row,H[j])!=G[i][j] for j in indices[:k]):
                continue
            H[i] = row
            cols = zip(*(H[j] for j in indices[:k+1]))
            key = tuple(sorted(max(t,tuple(-x for x in t)) for t in cols))
            if key not in seen:
                seen.add(key)
                yield from extend(k+1)
    yield from extend(0)
