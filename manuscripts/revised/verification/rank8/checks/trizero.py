"""Two commuting fixed simples. Upper bounds for three static codegrees."""
from fractions import Fraction as Q
from functools import cache
from math import isqrt
from tritails import val, column
from twoextra import modes
from tworanges import root


def rational(f,E):
    if f%2:return (1,)
    if f%4:return ()
    return val(f,E)


def missed(l,E):
    if l%4==0:return val(l,10-E)
    if l%12!=6 or E==4 or l>=312:return ()
    return (1-l//6,1+l//6)


@cache
def high(c,s):
    return min(t*root(Q(1,c))-j*s for j,t in modes(c) if j>=0)


def group(E,s,q,d):
    return tuple(c for c in (5,8,12,13,17)
                 if c*(s-Q(1,1000))**2<=1 and q<=high(c,s)+d)


def tail_h():
    e=Q(13,1000)
    for E in (2,4):
        for f in range(5,400):
            F=rational(f,E)
            if not F:continue
            z=Q(1,2)-Q(1,f)
            for l in range(6,400,2):
                s=z-Q(1,l)
                X=missed(l,E)
                if not X:continue
                if not group(E,s,1-Q(max(X),l)-Q(max(F),f),e):continue
                L=(s-Q(1,30000))**2+Q(2,f*f)+Q(2,l*l)+Q(3,16)+Q(2,3)*(z-Q(1,30000))**2
                low=max(3*L-Q(5,6)-s,2*s-Q(1,3)-Q(1,15000),Q(5,21)-2*s)
                for b in F:
                    r=max(Q(0),Q(abs(b),f)-e)
                    if Q(b*b,f)+r*r/z>E:continue
                    for x in X:
                        q=1-Q(x,l)-Q(b,f)
                        if q+e<low:continue
                        m=10-E-Q(x*x,l)-Q(b*b,f)
                        q2=max(0,abs(q)-e)**2
                        if q2>m*s or q2+Q(2*b*b,f*f)+Q(2*x*x,l*l)+2*r*r/3>1:continue
                        for c in group(E,s,q,e):
                            yield E,f,l,b,x,c


def tail_l():
    e=Q(9,500)
    for E in (2,4):
        for f in range(5,9):
            for h in range(f,34):
                z=Q(1,2)-Q(1,f)-Q(1,h)
                if z>=Q(27,100):continue
                if f==h and f%2==0:
                    pairs=((j,j) for j in range(1+isqrt(f*E//2)))
                else:
                    pairs=((b,y) for b in rational(f,E) for y in rational(h,E))
                for b,y in pairs:
                    r=Q(b,f)+Q(y,h)
                    q=1-r
                    if Q(b*b,f)+Q(y*y,h)+r*r/z>E:continue
                    for c in group(E,z,q,e):
                        yield E,f,h,b,y,c


def run():
    L=sorted(tail_l())
    H=sorted(tail_h())
    assert L==[(4,6,6,2,2,5),(4,6,6,2,2,8)]
    for E,f,l,b,x,c in H:
        assert E==2
        if f==5:
            assert (l,x) in ((16,10),(20,12)) and b==1
            assert not list(column(f,l,x,commuting=True))
        else:
            assert c==5 and f in (8,12) and l==6
    print("Commuting fixed points, large missed row",L)
    print("Commuting fixed points, large shared row",H)


if __name__=='__main__':
    run()
