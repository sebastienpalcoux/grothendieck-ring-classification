"""One bounded signed irrational pair over Q(sqrt(2)).
Weights on the two signs for the tail are rational. All tests are exact.
"""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from signedfour import rows, data
from signedtwelve import square, values


def statics(odd):
    for f in range(4,9):
        for g in range(f,401):
            x=1-Q(1,f)-Q(1,g)
            if x>=Q(77,100):continue
            if f!=g and not square(f*g*(1 if odd else 2)):continue
            if f==g and not odd and f<8:continue
            if f==5 and g!=20:continue
            if f==6 and g!=12:continue
            for a,b in product(values(f,f==g),values(g,f==g)):
                if f==g and a!=b and (a%2 or b%2 or a>b):continue
                if f==4 and (a>0 or (g==4 and b>0)):continue
                z=1-Q(a,f)-Q(b,g)
                n=2*(Q(a,f)**2+Q(b,g)**2)
                c=Q(a*a,f)+Q(b*b,g)
                if z<=0 or n+z*z/3>1 or c+z*z/x>8:continue
                yield f,g,a,b,x,z,n,c


corners=[(Q(1,2),1),(Q(5,8),Q(3,4)),(Q(11,16),Q(1,2)),
         (Q(25,36),Q(4,9)),(Q(3,4),Q(1,5))]


def tail_bound(x,z):
    # One common bound with the larger errors allowed at finite scale.
    r=Q(3,20)
    v=1-r*r
    L=x-Q(15,10**6)
    H=Q(582,100)+v/2
    return v*H*L**2/(H+v)+max(Q(0),z-Q(15,1000)+r*L)**2/3


def tail(f,g,a,b,x,z):
    if f==6 and (a-b)%3:
        return False
    if (f,g,a,b) not in ((4,8,0,4),(4,16,0,10)):
        assert any(x>=s and z>=t for s,t in corners)
    return tail_bound(x,z)<=Q(1,2)


def small():
    for i in range(2,7):
        C=data(i,1,2)[3]
        options=list(statics(i%2))
        for k in range(2,5*int(C),2):
            if i%2==0 and k%4:continue
            _,_,_,w,v=data(i,k,2)
            if w>=1 or v>=Q(1,2):continue
            for f,g,a,b,x,z,n,c in options:
                y=x-w
                O=(y/Q(586,1000))**2
                if y<=0 or 2*O+2*v*v+y*y/2>=Q(1,2):continue
                for A,B,_,_,q,t,cost in rows(i,k,2):
                    if n+q*q+(z-q)**2/2>1:continue
                    if c+cost+(z-q)**2/y>8:continue
                    upper=min((Q(1,2)-2*(v+sg*t)**2-
                               (y+sg*(z-q))**2/2)/2 for sg in (-1,1))
                    if upper<=O:continue
                    yield (f,g,a,b,i,k,A,B,y,w,q,upper)


def run():
    assert all(tail_bound(x,z)>Q(503,1000) for x,z in corners)
    large=[(f,g,a,b) for odd in (0,1)
           for f,g,a,b,x,z,_,_ in statics(odd) if tail(f,g,a,b,x,z)]
    print("One fixed signed pair at eight, tail:",large)
    assert large==[(4,8,0,4),(4,16,0,10)]
    counts=Counter()
    splits=set()
    for row in small():
        f,g,a,b,i,k,A,B,y,w,q,upper=row
        counts[row[:5]]+=1
        assert upper<Q(55,1000) and upper<=(y/Q(344,1000))**2
        if (4/y/(k&-k)).denominator%2==0:continue
        for mask in product((0,1),repeat=4):
            if not any(mask):continue
            masses=[y/2,y/2,Q(1,f),Q(1,g)]
            if sum(i*j for i,j in zip(mask,masses)).denominator%2:
                splits.add((f,g,i,k,mask))
                assert (f,g,i,k,mask)==(4,8,6,360,(1,1,0,1))
                assert q!=w+Q(1,4)
    print("Low indices:",sorted(counts.items()))
    print("Possible parts away from I by mass:",sorted(splits))


if __name__=="__main__":
    run()
