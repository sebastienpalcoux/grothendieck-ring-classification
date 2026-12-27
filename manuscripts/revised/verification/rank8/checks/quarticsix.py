"""A six in the spherical quartic case. Scalar bounds and the rational lengths."""
from functools import cache
from math import gcd, prod
from quarticfour import F, high, ds, cyclic, windows, prices, ordp, oddpart


@cache
def limit(p):
    # Minimize m Q+R at Q=(8s-3)/5, using 4W <= 8/19 + 4*10^-40.
    return min((b+F(8,19)+F(1,2)+(m+F(1,2))*F(3,5))
               /(l+1+F(8,5)*(m+F(1,2)))
               for l,m,b in windows(p)[1] if 0<=m<=2)


def fits(p,s,q):
    return prices(p,s,q,max(s+(q-1)/2,5*s-2*q-2),F(8,19))


def run():
    fields=high()
    assert max(map(limit,fields))<F(671,1000)
    short=[p for p in fields if limit(p)>=F(7,12)]
    assert len(short)==9
    ram=[p for p in short if prod(ds(p))%3==0 and cyclic(p)%3==1]
    assert max(map(limit,ram))<F(627,1000)
    assert all(not fits(p,F(7,12),F(2,3)) for p in ram)
    rows=[]
    for j in range(3,46,6):
        for k in (12,21):
            for t in (9,36):
                n=6,6*j,k,t
                s=1-sum(F(1,r) for r in n)
                if ordp(s.denominator,3)!=max(ordp(r,3) for r in n):continue
                for p in short:
                    if s>limit(p):continue
                    u=prod(n)*cyclic(p)
                    # Only odd primes dividing a supplementary length are prescribed.
                    if gcd(prod(n),oddpart(u))!=1:continue
                    if u//3**ordp(u,3)%3!=1:continue
                    rows.append((n,ds(p)))
                    assert not fits(p,s,1-F(j+1,6*j)-F(1,9))
    assert rows==[((6,90,12,9),(5,b,b)) for b in (15,20)]
    print('Quartic six: fields, ramified with square residue, rational tests',
          len(short),len(ram),rows)


if __name__=='__main__':
    run()
