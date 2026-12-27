"""The remaining Pauli parameters modulo ten odd primes."""
from fractions import Fraction as Q
from functools import cache
from math import gcd, isqrt

from pell import disc, fundamental, slots

FIELDS = [(1,3),(1,5),(1,7),(1,11),(1,13),(1,15),(3,15),(5,15)]
PRIMES = (3,5,7,11,13,17,19,29,31,41)


def coefficients():
    pool = set()
    for x in [1]+list(range(2,201,2)):
        step = max(1,x*x-1)
        for n in range(step,200*x+1,2*step):
            pool.update((Q(x,n),Q(-x,n)))
    large = [c for c in pool if 4*abs(c)>=1]
    pairs = [(c,d) for c in large for d in pool]
    pairs += [(d,c) for c in large for d in pool if 4*abs(d)<1]
    print("Pauli residues: admissible, large, pairs",len(pool),len(large),len(pairs))
    return sorted(pairs)


@cache
def cycle(s,p):
    # All norm-one units with odd rational part, including the identity.
    a = fundamental(s)
    b = isqrt((a*a-1)//s)
    assert a*a-s*b*b == 1
    x,y = 1,0
    out = []
    while True:
        out.append((x,y))
        x,y = (x*a+y*b*s)%p,(x*b+y*a)%p
        if x==1 and y==0:
            return out


@cache
def allowed(params,p,c,d):
    s,t,m = params
    first,second,third = (cycle(r,p) for r in params)
    den = (t*c*c-s*d*d)%p
    if den==0:
        return None
    ratio = 8*s*t*pow(den,-1,p)%p
    rows = set()
    for j,(A,x) in enumerate(first):
        lam = (A+c*x)%p
        for k,(B,y) in enumerate(second):
            if (B+d*y-lam)%p:
                continue
            M = (A-B)*ratio%p
            for l,(C,z) in enumerate(third):
                if (M*lam-4*(1+A*B+(A+B)*C))%p==0:
                    rows.add((j,k,l))
    return (len(first),len(second),len(third)),frozenset(rows)


def compatible(params,c,d):
    s,t,m = params
    lists = []
    for p in PRIMES:
        if (s*t*c.denominator*d.denominator)%p==0:
            continue
        u,v = (x.numerator*pow(x.denominator,-1,p)%p for x in (c,d))
        table = allowed(params,p,u,v)
        if table is not None:
            periods,rows = table
            if not rows:
                return False
            lists.append((periods,set(rows)))
    changed = True
    while changed:
        changed = False
        for periods,rows in lists:
            for sizes,other in lists:
                if rows is other:
                    continue
                a,b,c0 = map(gcd,periods,sizes)
                if a*b*c0==1:
                    continue
                image = {(i%a,j%b,k%c0) for i,j,k in other}
                bad = {(i,j,k) for i,j,k in rows if (i%a,j%b,k%c0) not in image}
                if bad:
                    rows.difference_update(bad)
                    if not rows:
                        return False
                    changed = True
    return True


def run():
    pairs = coefficients()
    survivors = []
    L = 10**9
    for a,b in FIELDS:
        params = slots(a,b)
        s,t,m = params
        f = disc(m)
        u,v,w = (isqrt(L*L//r) for r in (s,t,f))
        tried = 0
        keep = []
        for c,d in pairs:
            if L-1000+c*u+d*v-2 > (Q(3,2) if f%2 else 2)*(w+1):
                continue
            tried += 1
            if compatible(params,c,d):
                keep.append((str(c),str(d)))
                survivors.append((a,b,c,d))
        print("Pauli residues",a,b,tried,keep)
    assert survivors==[(1,3,Q(-1,3),Q(-2,3)),(1,11,-1,Q(-2,3)),(5,15,-1,-1)]


if __name__ == "__main__":
    run()
