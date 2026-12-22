"""Supplementary character orbits of size three and four, rational lengths."""
from fractions import Fraction as F
from quarticfour import (high, ds, cyclic, oddpart, ordp, indicators, prices)
from quarticrat import upper, tilted

CAP=F(4,7)


def test(p,f,m,u,h=0,z=0):
    s=1-F(m,f)-(F(1,h) if h else 0)
    q=1-F(u,f)-z
    if h==100:q=max(q,2*s-1)
    if q<2*s-1 or q>1:return False
    r=s+(q-1)/2
    if f==9:
        if ds(p)==(5,15,15):return False
        if h==100:
            q=max(q,2*s-F(7,9));r=s+(q-1)/2
        elif q<2*s-F(7,9):return False
        if h<100 and (cyclic(p)*(h//3**ordp(h,3)))%3!=1:return False
        if h==9 and all(d%3 for d in ds(p)):
            if not tilted(p,s,q,F(2,3),CAP):return False
    if h!=100:
        a=F((u-2*m)**2,m*f*f)
        if h:a+=(z-F(2,h))**2
        if (1+q-2*s)*(2-q+2*s)<4*a:return False
        if q==2*s-1:return False  # all f here have an odd divisor
        r=max(r,5*s-2*q-2)
        if f%3 and (not h or h%3):r=max(r,s)
    return prices(p,s,q,r,CAP)


def run():
    a=[]
    b=[]
    for p in high():
        for f in (10,12,13):
            for u in indicators(f,4):
                if test(p,f,4,u):a.append((ds(p),f,u))
        for f in (9,13,14):
            for h in range(8,101):
                if 1-F(3,f)-F(1,h)>upper(p,CAP):break
                if h<100 and (cyclic(p)%oddpart(f*h) or f==9 and h%9):
                    continue
                for u in indicators(f,3):
                    if h==100:
                        assert not test(p,f,3,u,100,F(283,1000))
                        continue
                    for w in indicators(h,1):
                        if test(p,f,3,u,h,F(w,h)):
                            b.append((ds(p),f,h,u,w))
    print("Rational lengths on a quartic orbit",a)
    print("Rational lengths on a cubic orbit and a singleton",b)
    assert a and all((f==10 and u==6 and d in
                      ((5,15,15),(5,20,20),(8,16,16))) or
                     (f==12 and d==(5,15,15) and u==6) for d,f,u in a)
    assert len(a)==4 and len(b)==5
    assert set(b)=={((5,12,60),9,9,3,1), ((8,12,24),9,9,3,1),
                    ((8,16,16),9,18,3,4), ((5,20,20),9,18,3,2),
                    ((5,20,20),9,18,3,4)}



if __name__=="__main__":run()
