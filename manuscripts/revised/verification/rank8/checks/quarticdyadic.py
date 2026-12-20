"""A quadratic pair partnering a dyadic valuation-one position."""
from functools import cache
from quarticfour import (F, H2, high, ordp, root, windows, indicators,
                         prices, ds, oddpart, factors)
from quartic_field import quadratic_rays


@cache
def starts(d):
    out=[]
    for v,X,Y,r in quadratic_rays(d,1200,1):
        if Y<=0:continue
        u=X//v
        for m in range(1,2400//X+1):
            if m*m*d*Y*Y>=(2400-m*X)**2:continue
            if 2*ordp(m)+ordp(v)!=1+ordp(d):continue
            if 2*d*d*Y*Y>m*m*v*v:continue
            for h in range(6,m+1,4):
                if m%h or u*h%m:continue
                c=u*h//m-1
                if c not in indicators(h,1):continue
                assert F(c+2,h)<=F(1,3)
                out.append((d,v,X,Y,m,h,c))
    return out


def run():
    rows=set()
    lengths=set()
    records=[]
    for p in high():
        for i,(d,_,_) in enumerate(p):
            if d%2 or (i and p[1][0]==p[2][0]):continue
            assert sum(root(H2(a,2,1)) for a in p)<F(1918,1000)
            assert sum(root(H2(a,2,1)*(F(17,8) if j==i else 1))
                       for j,a in enumerate(p))<F(2242,1000)
            # At four use 4W<=.4+4*10^-40, Q=s+1/4, R>=s+(Q-1)/2.
            assert min((b+F(2,5)+F(3,8)-q/4)/(l+q+F(3,2))
                       for l,q,b in windows(p)[1])<F(51,100)
            # In the other cases minimize qQ+R using the last two
            # lower bounds on R of the three rotations section.
            limit=min((b+F(4,7)+F(9,10)+(q+F(1,2))*F(3,5))
                      /(l+1+F(8,5)*(q+F(1,2))) for l,q,b in windows(p)[1])
            for d,v,X,Y,m,h,c in starts(d):
                line=(d,v,X,Y,m,h,c)
                z=F(c+2,h)
                if F(1,4)<=F(3,4)-z<F(51,100):
                    rows.add(line)
                    assert any(ordp(d*v*h,l)%2 for l in (3,7))
                if F(7,8)-z>limit:continue
                for g in range(8,1600,4):
                    s=1-F(1,g)-z
                    if s>limit:break
                    if s<F(1,4):continue
                    t=oddpart(d*v*h*g)
                    if p[1][0]!=p[2][0] and t>1:continue
                    if any(l%4==3 for l in factors(t)):continue
                    for a in indicators(g,1):
                        q=1-F(a,g)-z
                        if q<abs(2*s-1):continue
                        r=max(5*s-2*q-2,s+(q-1)/2)
                        if not prices(p,s,q,r,F(4,7)):continue
                        lengths.add(line+(g,))
                        assert h==6 and ordp(g,3)==1
                        assert 2*ordp(m,3)+ordp(v,3)>2
                        records.append((ds(p),line,g,a))
    print("Dyadic quadratic partner at four, before parity",sorted(rows))
    print("  other lengths before the pairing at three",sorted(lengths))
    good=[r for r in records if (r[2]+6)%9==0 and (r[3]-r[1][-1])%3==0]
    print("  before and after pairing",len(records),good)
    assert good==[((5,8,40),(8,1,6,2,36,6,0),48,12)]


if __name__=='__main__':run()
