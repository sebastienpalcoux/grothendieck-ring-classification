"""The two short positions beside the long quadratic pair.
Exact rational intervals. The output of retained() is also used with
conductors 5, 8, 12, for which a separate argument is needed.
"""
from fractions import Fraction as Fr
from functools import cache
from math import gcd, isqrt
from itertools import product
from quarticbounded import (LOW, HIGH, AMIN, BASE, R, Pair, axis, axes, sf,
                            mass, group, integer_indicators, pair_indicators,
                            quadratic_rays)

eps=Fr(26,10**5)
err=Fr(18,1000)
small=Fr(2,10**5)
fields=(5,8,12)


@cache
def up(q):
    return Fr(isqrt(max(0,int(q*R**2)))+1,R)


@cache
def norms(g):
    return tuple(sorted({1,quadratic_rays(g,10**30,1)[1][0]}))


@cache
def rationals(d):
    out=[]
    for r in range(4,2000//AMIN[d]+1):
        for s in range(r,1101):
            a=Fr(r+s,r*s)
            if 1000*a<AMIN[d]:break
            if 1000*(1-a)<LOW[d]+AMIN[d]:continue
            if r==s==5:continue
            out.append((r,s,a))
    return out


@cache
def choices(p):
    if isinstance(p,Pair):
        return tuple((b,) for b in pair_indicators(p,1))
    r,s=p
    if r==s:
        return tuple((b,) for b in integer_indicators(r,2))
    return tuple(product(integer_indicators(r,1),integer_indicators(s,1)))


def pairs(d,g):
    for r,s,a in rationals(d):
        ns=tuple(n for n in norms(g) if r==s or sf(g*n*r*s)==1)
        if ns:yield (r,s),a,ns
    for h in (d,g,axis(d,g)):
        if h>2000:continue
        for p in group(d,h,h!=g):
            x=600-p.m*p.n*p.u
            if x<0 or p.m**2*p.Y**2*h>x*x:continue
            ns=tuple(n for n in norms(g) if sf(h*p.n*g*n)==1)
            if ns:yield p,mass(p),ns


def retained(d,g):
    Z=up(Fr(2,g))+err
    T=up(Fr(4,d))+eps
    for p,a,ns in pairs(d,g):
        pair=isinstance(p,Pair)
        z=1-a
        lower=Fr(LOW[d],1000)
        upper=min(Fr(HIGH[d],1000),z-Fr(AMIN[d],1000))
        v=Fr(gcd(g,4),2*g)
        w=Fr(gcd(d,4),d)
        if pair:
            delta2=a*a*p.V/(4+p.V)
            if p.g==d:upper=min(upper,up(w-2*delta2)+Fr(1,10**8))
            if p.g==g:v-=delta2
        lower=max(lower,z-up(v)-small)
        if upper<lower:continue
        if not pair and p[0]!=p[1]:
            r,s=p
            if 2-T-Z>Fr(1,2)+Fr(1,s)+up(Fr(8,s)):continue
        for G in choices(p):
            b=sum(Fr(i.c,i.m) for i in G)
            if a+b<2-T-Z or 1000*(2*a+b)<BASE[d]:continue
            cap=T
            Qhi=up(w)+eps
            if pair:
                y=G[0].y
                e=p.g*p.Y//p.n
                if (e+abs(y))**2>2*p.m*p.m:continue
                if p.g==d:
                    Qhi=min(Qhi,up(w-Fr(2*y*y,d*p.m*p.m))+eps)
                    cap=up(Fr(4,d)-Fr(2*(e-y)**2,d*p.m*p.m))+eps
            if a+b<2-cap-Z or upper+cap<1:continue
            Qhi=min(Qhi,cap-lower)
            base=sum(Fr(4*i.a*i.a,i.m*i.m*i.l) for i in G)
            t=max(lower,min(upper,2*z/3))
            Qlo=max(0,1-2*upper,2*lower-1,2*(base+t*t+2*(z-t)**2)-1)
            if Qlo>Qhi:continue
            B=sum(Fr(4*i.c*i.c,i.m*i.m*i.l) for i in G)
            C=sum(Fr(4*(2*i.a+i.c)**2,i.m*i.m*i.l) for i in G)
            if Qlo**2+B+2*max(0,1-b-Qhi)**2>1:continue
            if C+2*max(0,2*(z-upper)+1-b-Qhi)**2>4:continue
            yield p,a,ns,G,lower,upper,Qlo,Qhi,cap


def run():
    if not __debug__:raise SystemExit('Assertions must be enabled')
    for r in range(4,23):
        assert all(2*(1+b.c)<=r for b in integer_indicators(r,1))
    assert Fr(1,23)+(1+up(Fr(7)))/8<Fr(1,2)
    assert Fr(1,2)+Fr(1,1100)+up(Fr(8,1100))<Fr(587,1000)
    for d in fields:
        for g in axes():
            if g<=105 and d!=g:
                assert 2-up(Fr(4,d))-eps-up(Fr(2,g))-err>Fr(587,1000)
    out=[]
    for d in fields:
        for g in axes():
            if g>105 or g in fields:continue
            for p,a,ns,G,*_ in retained(d,g):
                if p==(5,10):
                    assert (d,g)==(5,24)
                    out.append((d,g,'five'))
                else:
                    assert len(G)==1 and G[0].m==6 and G[0].c==4
                    assert p==(6,6) or p==Pair(8,2,2,1,4,6) and d==8
                    out.append((d,g,'quadratic' if isinstance(p,Pair) else 'sixes'))
    print('Other conductors beside the long quadratic pair',sorted(out))
    assert len(out)==9


if __name__=='__main__':run()
