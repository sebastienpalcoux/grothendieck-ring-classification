"""Equal norm with a supplementary pair at eight."""
from silvergap import statics
from silverdata import f,B,C,T,indicators
from signedone import root
from fractions import Fraction as Q
from itertools import product
from collections import Counter

def gamma(both):
    if both:
        return Q(293,500),Q(8,10**7)
    return Q(345,1000),Q(34,10**7)


def small(both):
    gam,P=gamma(both)
    G=Q(9998,10000)/gam**2
    for i in range(2,7):
        opts=list(statics(i%2))
        for k in range(f.H[i],5*C[i],f.H[i]):
            w=Q(C[i],k)
            if w>Q(72,100):continue
            d=Q(T[i]-2,B[i]*k*k)
            if d>=Q(1,2):continue
            for g,h,a,b,x,z,n,c in opts:
                y=x-w
                lo=G*y*y
                if y<=0 or 2*lo+d+max(Q(0),y-2*P)**2/2>=Q(1,2):continue
                if abs(z)>root((8-c)*y)+root((8-c)*w):continue
                cost=Q(1,2)-2*lo
                for A,D,q,v,ci,u in indicators(i,k):
                    if c+ci>8 or n+q*q+(z-q)**2/2>1:continue
                    d0=8-c-ci
                    if (z-q)**2>y*d0:continue
                    err=2*P+2*root(d0*P)
                    upper=min((Q(1,2)-2*(u+sg*v)**2-max(Q(0),abs(y+sg*(z-q))-err)**2/2)/2 for sg in (-1,1))
                    if upper<=lo:continue
                    yield g,h,a,b,i,k,A,D,y,w,q,upper


def tail():
    for odd in (0,1):
        for g,h,a,b,x,z,_,_ in statics(odd):
            if g==6 and (a-b)%3:
                continue
            for j in range(21):
                r=Q(j,20)
                v=1-r*r
                L=x-Q(15,10**6)
                H=Q(582,100)+v/2
                if v*H*L*L/(H+v)+max(Q(0),z-Q(15,1000)+r*L)**2/3>Q(1,2):
                    break
            else:
                yield g,h,a,b


def run():
    assert not list(small(False))
    L=list(small(True))
    print("Eight, equal norm, short indices",sorted(Counter(u[:5] for u in L).items()))
    for g,h,a,b,i,k,A,D,y,w,q,upper in L:
        assert upper<Q(55,1000)
        if (4/y/(k&-k)).denominator%2==0:
            continue
        for mask in product((0,1),repeat=4):
            if not any(mask):
                continue
            masses=[y/2,y/2,Q(1,g),Q(1,h)]
            if sum(r*s for r,s in zip(mask,masses)).denominator%2:
                assert (g,h,i,k,mask)==(4,8,6,360,(1,1,0,1))
                assert q!=w+Q(1,4)
    R=list(tail())
    print("  tail",R)
    assert R==[(4,8,0,4),(4,16,0,10)]


if __name__=="__main__":
    run()
