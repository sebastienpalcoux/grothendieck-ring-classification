#!/usr/bin/env python3
"""Exact checks for the modular-category statements. Standard library, Python 3.10+.

Use the cyclotomic arithmetic in verify.py, without using its group calculations.
For SU(2) we build the modular word before making a prediction about any block.
The power basis is an integral basis. No floating point estimates are used.
"""
from collections import Counter
from fractions import Fraction
from math import gcd
from itertools import product
from functools import lru_cache
from verify import Cyclo, crt, vp, components, check_unitary, phi


if not __debug__:
    raise SystemExit("Assertions are required. Do not use -O.")


class Compact(Cyclo):
    """Bound the caches for the denser cyclotomic fields in the sine series."""
    @lru_cache(8192)
    def add(self, a, b):
        return tuple(x+y for x,y in zip(a,b))

    @lru_cache(32768)
    def mul(self, a, b):
        if a == self.zero or b == self.zero:
            return self.zero
        if not any(a[1:]):
            return self.scale(a[0],b)
        if not any(b[1:]):
            return self.scale(b[0],a)
        d = self.d
        out = [0]*(2*d-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y:
                        out[i+j] += x*y
        for i in range(d-2,-1,-1):
            c = out[i+d]
            if c:
                for j,w in enumerate(self.mod[:-1]):
                    if w:
                        out[i+j] -= c*w
        return tuple(out[:d])


def primes(n):
    ans = []
    i = 2
    while i * i <= n:
        if n % i == 0:
            ans.append(i)
            while n % i == 0:
                n //= i
        i += 1
    return ans + ([n] if n > 1 else [])


def valuation(K, p):
    """Minimum normalized valuation over p by actual integral division.

    1/(1-u) = sum((h-1-j)u^j)/h for u primitive of order h.
    All valuations of the quantities tested in this family agree.
    """
    h = p ** vp(K.n, p)
    assert h > 1
    num = K.sum(K.scale(h-1-j, K.z(j*K.n//h)) for j in range(h-1))
    deg = len(phi(h))-1
    found = {}
    def value(x):
        assert x != K.zero
        if x not in found:
            t = x
            d = 0
            while True:
                y = K.mul(t, num)
                if any(a % h for a in y):
                    break
                t = K.div(y, h)
                d += 1
                assert d < 64*deg
            found[x] = Fraction(d, deg)
        return found[x]
    assert value(K.num(p)) == 1
    return value


def word(K, labels, e):
    # S contains two monomials divided by sqrt(n), with the factor i.
    # Expand T^-e S T^-e S^-1 T^-e. S^-1 = S here. Return n times W.
    def entry(i, j):
        return K.sum(K.scale(-a*b, K.z(-e*(i*i+j*j+t*t-3)+2*t*(a*i+b*j)))
                     for t in labels for a,b in ((1,1),(-1,-1),(1,-1),(-1,1)))
    return {(i,j): entry(i,j) for i in labels for j in labels}


def su2_block(K, m, p, W, B, delta, val, counts):
    n = 2*m
    P = p**vp(n,p)
    Q = n//P
    c = pow(Q,-1,P)
    r = min(B) % Q
    regular = 2*r % Q != 0
    if regular:
        X = list(range(P))
        sign = {i: 1 if i % Q == r else -1 for i in B}
        anchor = 0
    else:
        anchor = 1
        X = list(range(1,P,2)) if P%2 else list(range(1,P//2))
        sign = {i: 1 if i % P in X else -1 for i in B}
    label = {sign[i]*i % P:i for i in B}
    assert set(label) == set(X) and len(X) == len(B)
    a = label[anchor]
    d = max(delta[i] for i in B)
    top = {x for x in X if delta[label[x]] == d}
    assert top == (set(X) if regular else {x for x in X if gcd(P,x)==1})
    assert a in [label[x] for x in top]
    z = lambda h: K.z(h*(K.n//P))
    size = len(X)
    counts["blocks"] += 1
    counts["paired_residues" if regular else "self_inverse"] += 1
    if d.denominator > 2:
        counts["fractional_twice_defect"] += 1
    # Change signs to the representatives in the paper.
    w = {(x,y):K.scale(sign[label[x]]*sign[label[y]],W[label[x],label[y]])
         for x,y in product(X,repeat=2)}
    f = {(x,y): z(-c*x*y) if regular else K.add(z(-c*x*y),K.scale(-1,z(c*x*y)))
         for x,y in product(X,repeat=2)}
    for x,y in product(X,repeat=2):
        assert K.mul(w[x,y],f[anchor,anchor]) == K.mul(f[x,y],w[anchor,anchor])
        if w[x,y] == K.zero:
            assert x not in top and y not in top
        else:
            diff = val(w[x,y])-vp(n,p)+min(delta[label[x]],delta[label[y]])
            assert diff >= 0 and (diff==0) == (x in top or y in top)
        counts["block_entries"] += 1
    # The equality criterion from the absolute norms, compared with the list.
    equality = True
    for i in B:
        twice = 2*delta[i]
        if twice.denominator != 1 or K.scale(p**int(twice),K.mul(W[i,a],K.bar(W[i,a]))) != K.num(n*n):
            equality = False
    assert equality == (regular or P in (3,4,8))
    counts["mass_one"] += int(equality)
    # Test the multiplication with a=0 on a Fourier block, a=1 on a sine block.
    # Ratios are evaluated as algebraic integers by geometric summation.
    ratios = {(x,y): (z(-c*x*y) if regular else
                       K.sum(z(c*y*(x-1-2*t)) for t in range(x)))
              for x,y in product(X,repeat=2)}
    for x,y in product(X,repeat=2):
        assert K.mul(ratios[x,y],w[anchor,y])==w[x,y]
        if regular:
            out = [(x+y)%P]
        else:
            M = P if P%2 else P//2
            out = list(range(abs(x-y)+1,min(x+y,2*M-x-y),2))
        assert all(t in X for t in out)
        for k in X:
            assert K.mul(ratios[x,k],ratios[y,k])==K.sum(ratios[t,k] for t in out)
        counts["basis_products"] += 1
    # An image of the anchor under any line symmetry must have the same
    # entrywise absolute values. Exhibit a symmetry for every such candidate.
    candidates = {b for b in top if all(
        K.mul(w[i,b],K.bar(w[i,b]))==K.mul(w[i,anchor],K.bar(w[i,anchor])) for i in X)}
    if regular:
        images = {g:(lambda y,g=g:(y+g)%P) for g in X}
        phases = {g:(lambda i,g=g:z(-c*i*g)) for g in X}
    else:
        images = {1:lambda y:y}
        phases = {1:lambda i:K.one}
        if P%2 == 0 and P>=8:
            images[P//2-1] = lambda y:P//2-y
            phases[P//2-1] = lambda i:K.num((-1)**(i-1))
    assert candidates == set(images)
    e = crt(K.n,p)
    T = {x:e*(label[x]**2-1) for x in X}
    for g,perm in images.items():
        assert perm(anchor)==g and sorted(perm(y) for y in X)==X
        q = T[g]-T[anchor]
        for y in X:
            assert K.mul(K.z(T[perm(y)]-T[y]),phases[g](y)) == K.z(q)
            assert K.mul(w[anchor,y],w[anchor,y]) == K.mul(
                K.mul(K.z(2*q),phases[g](g)), K.mul(w[anchor,perm(y)],w[anchor,perm(y)]))
            for i in X:
                assert K.mul(phases[g](i),ratios[i,y])==ratios[i,perm(y)]
        for h in images:
            assert phases[g](h)==phases[h](g)
            assert K.mul(K.z(T[perm(h)]-T[anchor]),phases[g](h)) == K.z(q+T[h]-T[anchor])
        counts["symmetries"]+=1
    grade = {x:tuple(phases[g](x) for g in phases) for x in X}
    assert len(set(grade.values())) == len(phases)
    for eta in set(grade.values()):
        assert K.scale(len(phases),K.sum(
            K.mul(w[x,anchor],K.bar(w[x,anchor])) for x in X if grade[x]==eta))==K.num(n*n)


def su2(k, counts):
    m = k+2
    labels = list(range(1,m))
    n = 2*m
    K = Compact(2*n)
    S = {(i,j): K.add(K.z(m-2*i*j),K.scale(-1,K.z(m+2*i*j)))
         for i,j in product(labels,repeat=2)}
    for i,j in product(labels,repeat=2):
        assert K.sum(K.mul(S[i,t],S[t,j]) for t in labels) == K.num(n*(i==j))
    columns = {j:K.add(K.z(2*j),K.z(-2*j)) for j in labels}
    for i,j in product(labels,repeat=2):
        # The recurrence for the path generator, including the two ends.
        assert K.mul(columns[j],S[i,j])==K.add(S.get((i-1,j),K.zero),S.get((i+1,j),K.zero))
    for p in primes(n):
        counts["level_prime_cases"] += 1
        P = p**vp(n,p)
        Q = n//P
        e = crt(K.n,p)
        W = word(K,labels,e)
        Z = [[W[i,j] for j in labels] for i in labels]
        check_unitary(Z,n,K)
        blocks = [[i+1 for i in B] for B in components(Z,K)]
        val = valuation(K,p)
        delta = {j:Fraction(vp(n,p),2)-val(S[1,j]) for j in labels}
        for i in labels:
            assert delta[i]>=0
            B = next(B for B in blocks if i in B)
            assert B==[j for j in labels if K.red(columns[i],p)==K.red(columns[j],p)]
            assert B==[j for j in labels if (i-j)%Q==0 or (i+j)%Q==0]
            predicted=Fraction(vp(n,p),2)
            if 2*i%Q==0:
                predicted-=Fraction(1,len(phi(P//gcd(P,2*i)))-1)
            assert predicted==delta[i]
        for B in blocks:
            su2_block(K,m,p,W,B,delta,val,counts)
        if k==7:
            report = [','.join(str(delta[i]) for i in B) for B in blocks]
            print("SU(2) level 7 at",p,"defects in each block:",report)
    # The arithmetic methods carry caches shared by all field instances.
    for method in (K.scale,K.add,K.mul,K.bar,K.red,K.div):
        method.cache_clear()


if __name__=="__main__":
    counts=Counter()
    for k in range(1,31):
        su2(k,counts)
    print("PASS  SU(2) levels 1 through 30, every prime dividing 2(k+2).")
    for key in sorted(counts):
        print(" ",key,counts[key])
