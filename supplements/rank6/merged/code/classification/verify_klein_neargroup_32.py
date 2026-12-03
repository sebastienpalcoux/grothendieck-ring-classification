"""The two-torsion sum for finite quantum dilogarithms on groups of order 32."""
from collections import Counter
from itertools import product

# The primitive eighth root z maps here from Z[zeta_8]; sqrt(2) = z+z^(-1).
p = 65521
assert all(p % n for n in range(2, 257))
z = next(t for t in range(2, p) if pow(t, 4, p) == p - 1)
root = [pow(z, j, p) for j in range(8)]
s2 = (root[1]+root[-1]) % p
assert s2*s2 % p == 2

def check(moduli, exponents):
    group = list(product(*(range(n) for n in moduli)))
    twice = {tuple(2*x % n for x,n in zip(g,moduli)) for g in group}
    two = [i for i,g in enumerate(group) if not any(2*x % n for x,n in zip(g,moduli))]
    assert all((exponents[i]%2) == 0 for i in two)
    # q on 2G is real, so sum_{2G} E(x) contains an uncancelled 2 sqrt(2).
    assert all(exponents[i]%4 == 0 for i,g in enumerate(group) if g in twice)
    inv_gauss = sum(root[-u % 8] for u in exponents)*pow(4*s2,-1,p) % p
    lam = next(h for h in root if h**3 % p == inv_gauss)
    counts = Counter((group[i] in twice, exponents[i]%8) for i in two if i)
    scale = len(two)*pow(4*s2,-1,p) % p
    # For u != 0, u = -u, E(u) = +/- z^{-exponent(q(u))/2}.
    coeff = [(scale*inside*root[-(v//2)%8] - lam*root[v//2]) % p
             for inside,v in counts]
    targets = {((lam-scale)*(2*s2+sign*3)) % p for sign in [1,-1]}
    for signs in product(*(range(-n,n+1,2) for n in counts.values())):
        assert sum(a*b for a,b in zip(coeff,signs)) % p not in targets

for moduli in [(2,)*5,(4,2,2,2),(4,4,2)]:
    group = list(product(*(range(n) for n in moduli)))
    tested = 0
    if moduli.count(4) == 2:
        for a,b,c,s in product(range(8),range(4),range(8),(1,-1)):
            if (a*c-b*b)%2 == 0:
                continue
            check(moduli, [a*x*x+2*b*x*y+c*y*y+2*s*w for x,y,w in group])
            tested += 1
    else:
        m = moduli.count(2)
        for a in ((1,3,5,7) if 4 in moduli else (0,)):
            for k in range(m+1):
                signs = [-1]*k + [1]*(m-k)
                check(moduli, [a*g[0]**2+2*sum(t*y for t,y in zip(signs,g[-m:]))
                               for g in group])
                tested += 1
    print(moduli, tested, "quadratic forms excluded")
