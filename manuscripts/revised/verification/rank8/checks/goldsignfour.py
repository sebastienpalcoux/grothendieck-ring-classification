"""Active partner of a scale-two pair and four signed pairs at five."""
from math import isqrt
from fractions import Fraction as Q
from goldsignone import f,C,B,M,T,root
from golden import (chars,degree,unit,mul,conj,norm,data,square_cost, lengths,pos)
from functools import lru_cache
from itertools import product

@lru_cache(None)
def opts(z,m=1):
    j,k=z
    w,e,_=data(z)
    if k%2:
        return [(w,-e,square_cost(w,e,w,-e),None)]
    a,b=unit(-(j//2))
    l,r,_=lengths(j,k)
    def interval(x,t):
        h=isqrt(7*m*m*(t-x*x))
        return range(m*x-h+(h+m*(t-x))%2,m*x+h+1,2)
    A,D=mul(unit(j//2),conj(degree(j,1)))
    R=m*k*B[j]
    result=[]
    for i,v in product(interval(a,l),interval(b,r)):
        x,y=mul((i,v),(A,D))
        if m*(2*x+y)**2>R*R or 25*m*y*y>R*R:continue
        c,d=Q(2*x+y,R),Q(-5*y,R)
        if any(m*(h*e+d)**2>(h+1)**2 for h in (1,2)):continue
        cost=square_cost(w,e,c,d)
        if cost*m<=8:
            result.append((c,d,cost,(i,v)))
    return result

def base(A,upper,lower=0):
    for i in range(1,len(C)):
        if f.big(i,C[i]+1,A):break
        step=f.H[i]
        for k in range((C[i]//step+1)*step,upper*C[i]+1,step):
            if f.big(i,k,A):break
            if 5*(T[i]-2)>=k*k*B[i] or (i==1 and k<lower):continue
            yield i,k
def tiny(tt=10000):
    t=Q(1,tt)
    h=3*t+root(7*t)
    for k in range(2,25):
        I=(1,k);w,d,_=data(I)
        for L in base(600,25,k):
            if (I,L)==((1,3),(1,3)):continue
            v,e,_=data(L)
            y=1-w-v
            if y<=t or d*d+e*e>1:continue
            a=2*(t*y.denominator)**2/(y-t)
            z=max(Q(0),y-t-2*a)
            if d*d+e*e+5*z*z>1:continue
            for r,b,p,_ in opts(I,1+(I==L)):
                H=4*h-(2*w+r-1)**2
                if H<0 or p>8:continue
                for s,c,P,_ in opts(L,1+(I==L)):
                    if I==L and (r,b)!=(s,c):continue
                    u=1-r-s
                    R=8-p-P
                    if R*y<u*u or r*r+s*s+u*u/2>1:continue
                    if H<(2*v+s-1)**2+max(0,abs(2*y+u-1)-h)**2:continue
                    err=2*root((t+a)*R)
                    def cost(l):
                        Z=max(0,abs(u+l*y)-err-l*(t+2*a))
                        return ((l+1)**2-(l*d+b)**2-(l*e+c)**2-5*Z*Z)
                    if cost(0)<0:continue
                    O=min(cost(1)/10,cost(2)/40,Q(1,5))
                    if O<=0:continue
                    yield I,L,y,r,b,s,c,O

def partners(m):
    # Signed partner of (1,2), multiplicity m in a single local factor.
    for z in base(420*m,240):
        i,k=z
        if i%3==0 or (m==1 and k%4!=2) or (m==2 and k%4):
            continue
        w,d,_=data(z)
        if m*w>=Q(1,2) or m*d*d>=Q(3,4):
            continue
        a=w+Q(1,2*m)
        b=(1 if i%3==2 else -1)*Q(1,2*m)-d
        p=square_cost(w,d,a,b)
        if m*p>8 or m*b*b>1:
            continue
        yield z


def run():
    A=list(partners(1))
    D=list(partners(2))
    print("Five, dyadic partners of (1,2)",A,D)
    assert A==[(1,6),(1,10),(2,10),(2,30),(2,50)]
    assert all(Q(1,2)-2*data(z)[0]>=Q(1,5) for z in D)
    L=list(tiny())
    print("  tiny t, first and second short pairs",len(L),
          sorted(set(r[0] for r in L)),sorted(set(r[1] for r in L)))
    assert len(L)==14
    assert all(r[0]==(1,2) and r[1] not in A[1:] and
               r[2]>Q(1,4) and r[2].denominator<=20 for r in L)


if __name__=="__main__":
    run()
