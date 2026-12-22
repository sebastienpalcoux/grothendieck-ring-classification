"""Four moving signed pairs, discriminants 8 and 12.
Indicator values at the fixed pairs. Differences are divided by sqrt(r).
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import isqrt


def mul(z, y, r):
    a,b=z
    x,t=y
    return a*x+r*b*t,a*t+b*x


def codegree(i,k,r):
    x=(k,0) if i%2==0 else ((2*k,k) if r==2 else (3*k,k))
    for _ in range(i//2):
        x=mul(x,(3,2) if r==2 else (2,1),r)
    return x


def data(i,k,r):
    x,b=codegree(i,k,r)
    n=x*x-r*b*b
    return x,b,n,Q(2*x,n),Q(2*b,n)


@cache
def rows(i,k,r):
    x,b,n,w,v=data(i,k,r)
    if n%(4*r) or x%(2*r) or w>=1 or (r*v)**2>=1:
        return []
    out=[]
    # |a|, |d| <= sqrt(8 F) <= sqrt(16 x).
    h=isqrt(16*x)
    for a in range(x//2%2,h+1,2):
        for a0 in ([a,-a] if a else [0]):
            # Center d at b*a0/x.
            # Tr((a0+d sqrt(r))^2/F) = 2a0^2/x + 2rx(d-b*a0/x)^2/n.
            L=isqrt(4*n//(r*x))+2
            mid=b*a0//x
            for d in range(mid-L,mid+L+1):
                if (d-x//(2*r))%2:continue
                A,B=mul((a0,d),(x,-b),r)
                cost=Q(2*(a0*A+r*d*B),n)
                if cost>8:continue
                q,e=Q(2*A,n),Q(-2*B,n)
                if abs(q)>=1 or (abs(v)+abs(e))**2*r*r>=1:continue
                if r==2 and n%16==8 and q!=w:continue
                out.append((a0,d,w,v,q,e,cost))
    return out


def three(r):
    for i,k in product(range(1,4),range(1,111)):
        x,b,n,w,v=data(i,k,r)
        if x>110 or (110-x)**2<r*b*b:continue
        for a,d,w,v,q,e,cost in rows(i,k,r):
            if q==1 or q*q+(1-q)**2/3>1:continue
            if (1-q)**2/(1-w)+cost>8:continue
            upper=min((Q(1,r)-r*(v+sign*e)**2
                       -(1-w+sign*(1-q))**2/3)/2 for sign in (-1,1))
            if upper>0:yield (i,k,a,d,w,q,upper)


def two():
    g=Q(586,1000)
    for i,j in product((1,2),(2,3)):
        for k,l in product(range(2,77,2),range(2,51,2)):
            *_,w,v=data(i,k,2)
            *_,z,b=data(j,l,2)
            if (i==2 and k%4) or (j==2 and l%4):continue
            m=1-w-z
            if m<=0 or 2*(m/g)**2+m*m/2+2*v*v+2*b*b>Q(1,2):continue
            assert (i,k)!=(j,l)
            for A,B in product(rows(i,k,2),rows(j,l,2)):
                a,d,w,v,q,e,cost=A
                c,h,z,b,t,f,ct=B
                R=1-q-t
                if q*q+t*t+R*R/2>1 or R*R/m+cost+ct>8:continue
                if any(2*(m/g)**2+2*(v+sg*e)**2+2*(b+sg*f)**2+
                       (m+sg*R)**2/2>Q(1,2) for sg in (-1,1)):continue
                yield i,k,j,l,a,d,c,h


def far():
    for i,k in ((1,4),(1,6),(2,12),(2,16)):
        for a,d,w,v,q,e,cost in rows(i,k,2):
            if q*q+(1-q)**2/3>1 or cost+(1-q)**2/(1-w)>8:continue
            # Since L>1154, the error in replacing delta_L +/- epsilon_L
            # by w_L +/- Q_L is < 17/100.
            upper=min((Q(1,2)-2*(v+sg*e)**2-
                       max(Q(0),abs(1-w+sg*(1-q))-Q(17,100))**2/3)/2
                      for sg in (-1,1))
            if upper>=Q(1,288):yield i,k,a,d


def run():
    for r in (2,3):
        print("Four moving signed pairs, three large:",4*r,
              [tuple(map(str,row)) for row in three(r)])
    print("Two large, small indices:",list(two()))
    print("Two large, distant last index:",list(far()))


if __name__=="__main__":
    run()
