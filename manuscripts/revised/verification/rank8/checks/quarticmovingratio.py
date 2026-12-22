"""Quadratic ratio when the signed complementary codegrees may move."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt
from quartic_field import Field, ONE, fourier_num, minus, rays, scale
from quarticsignedratio import mode as testmode, root, compatible

FIELDS=[(8,12,24),(8,24,12),(12,8,24),(12,24,8),(5,8,40),(5,40,8),(8,5,40),(8,40,5),(5,12,60),(5,60,12)]


def triples():
    for d,b,c in FIELDS:
        for V in range(1,570):
            if isqrt(V*(V+4)//b)**2*b!=V*(V+4):continue
            yield d,b,c,V


def test(d,b,c,V,t,P,f):
    S=root(F(V,V+4));z=t*S
    Q1=max(abs(2*t-1),6*t*t-7*t+2,4*t+1/t-4)
    e=F(1,10**6)
    if d*max(Q1,t)**2>gcd(d,4)+e or root(F(d))*(Q1+t)>2+e:return
    if any(g*(z*z+f.get(g,0))>gcd(g,4)+e for g in (b,c)):return
    if d*(t*t+f.get(d,0))>gcd(d,4)+e:return
    for n in range(1,int(V*t)+1):
        pb=(F(2*n,V)-t)*S
        if not testmode(b,z,pb):continue
        H=1+n*(V*t-n)/(V*t*t)
        if P>=H:continue
        pc=P*(t-pb)/H-t
        if not testmode(c,z,pc):continue
        pd=-t-pb-pc
        if root(F(d))*(Q1+t)+(2 if d==5 else 1)*d*pd*pd>2+e or not testmode(d,t,pd):continue
        if any(g*(2*p*p+q*q+f.get(g,0))>4+e for g,p,q in [(d,pd,t),(b,pb,z),(c,pc,z)]):continue
        yield d,b,c,V,n,t,P,H/P-1


def pmany():
    for d,b,c,V in triples():
        for P in range(2,V//4+2):
            for u in range(1,(P-1)*57//100+1):
                t=F(u,P-1)
                if t<=F(3,10):continue
                yield from test(d,b,c,V,t,P,{})


@lru_cache(None)
def qfull(ds,bound):
    K=Field(ds)
    ll=[]
    for w,n in rays(K,bound,bound,bound):
        if len(set(K.orbit(w)))<4:continue
        if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):continue
        a=K.adjugate(w)
        if a[0]<n:continue
        lo=max(1,(100*a[0]+280*n-1)//(280*n));hi=100*a[0]//(172*n)
        f=fourier_num(K,a)
        for h in range(lo,hi+1):
            if K.sign(minus(scale(w,h),scale(ONE,bound)))>0:break
            if n*h**4%K.disc:continue
            t=1-F(a[0],4*n*h)
            if any(d*v>32*gcd(d,4)*(n*h)**2 for d,v in zip(K.ds,f)):continue
            ll.append((t,{d:F(v,32*(n*h)**2) for d,v in zip(ds,f)}))
    print('Signed quartic lengths',ds,len(ll))
    return ll


def pone(bound):
    for d,b,c,V in triples():
        for t,f in qfull(tuple(sorted((d,b,c))),bound):
            yield from test(d,b,c,V,t,1,f)

S=10**10
E=10**3


def rt(n):return isqrt(n*S)


@lru_cache(None)
def scaled_sigma(V):
    r=isqrt(V*S*S//(V+4))
    assert r*r*(V+4)<=V*S*S<(r+1)**2*(V+4)
    return r


def mul(x,y):return x*y//S


def sq(x):return mul(x,x)


def norm(x,y):
    return max(0,x,-y)


def joint(d,b,c,V,n,t,T,steps):
    # Endpoints for t, t*sigma and the signed values of the ordinary modes.
    r0=scaled_sigma(V);R=r0+1
    z=mul(t,r0);Z=mul(T,R)+1
    q=max(0,S-2*T,2*t-S,6*sq(t)-7*T+2*S,4*t+S*S//T-4*S)
    if d*max(t,q)**2>gcd(d,4)*S*S+E*S or rt(d*S)*(t+q)>(2*S+E)*S:return
    if any(g*z*z>gcd(g,4)*S*S+E*S for g in (b,c)):return
    if n*S>V*T:return
    ratio=2*n*S//V
    lo=ratio-T;hi=ratio+1-t
    p=mul(lo,r0 if lo>=0 else R)
    P=mul(hi,R if hi>0 else r0)+1
    def cut(g,q,p):
        return (g*p*p>gcd(g,2)*S*S+E*S or
                                        g*(2*p*p+q*q)>(4*S+E)*S or
                                        (g%2==0 and rt(g*S)*q+g*p*p>(2*S+E)*S))
    if cut(b,z,norm(p,P)):return
    H=S+n*max(0,V*t-n*S)*S*S//(V*T*T)
    I=S+n*(V*T-n*S)*S*S//(V*t*t)+1
    l=(t-P)*S//I-T
    h=(T-p)*S//H-t+1
    if cut(c,z,norm(l,h)):return
    pd=norm(-T-P-h,-t-p-l)
    if cut(d,t,pd):return
    a=2*S*S-(2 if d==5 else 1)*d*pd*pd
    Q=min(isqrt(gcd(d,4)*S*S//d)+1,a//rt(d*S)-t+1)+E
    if q>Q:return
    steps[0]+=1
    L=(S+Q)//2-sq(t)-sq(S-T)+1
    if L<0:return
    # Smallest permitted reciprocal sum of the b pair.
    u=max(0,(S-T-rt(L)-2)//2)
    V0={5:1,8:4,12:2,24:8,40:36,60:6}[b]
    N=2*sq(u)*V0//(V0+4)
    # Upper bounds on the two diagonal terms in the determinant.
    av=4*S//b-sq(z)-N-2*sq(norm(p,P))+E
    bv=2*S//b-sq(norm(p,P))-N+E
    if min(av,bv)<0:return
    steps[1]+=1
    m=max(0,N-max(mul(z,P),mul(Z,P))-E)
    if av*bv<m*m:return
    steps[2]+=1
    yield d,b,c,V,n,t,p,h,u,N,av,bv,m


def calc(sub):
    steps=Counter();out=[]
    for d,b,c,V in triples():
        for t in range(3*S//10,57*S//100,S//sub):
            T=t+S//sub
            z=mul(t,scaled_sigma(V))
            if any(g*z*z>gcd(g,4)*S*S+E*S for g in (b,c)):break
            for n in range(1,V*T//S+1):
                out.extend(joint(d,b,c,V,n,t,T,steps))
    print("Quadratic supplementary pair",steps[0],steps[1],steps[2])
    assert not out

def reject(rows,n):
    rows=list(rows)
    remain=[x for x in rows if all(compatible(x[0],x[2],x[-1],m) for m in range(2,125))]
    print("Quadratic ratio, residue test",len(rows),len(remain))
    assert len(rows)==n and not remain


def run():
    reject(pmany(),120)
    reject(pone(10**5),2)
    calc(1000)


if __name__=='__main__':
    run()
