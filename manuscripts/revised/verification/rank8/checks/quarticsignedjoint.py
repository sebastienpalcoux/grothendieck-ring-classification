"""Large signed quartic lengths, with no second tiny q.

The only external data are small linear certificates for unilateral
bounds, checked using quarticsignedequalnorm.
"""
from bisect import bisect_left, bisect_right
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt
from pathlib import Path
import json
import sys

from quartic_field import Field, ONE, rays, scale, minus, galois_units, fourier_num
from quartictracedual import gdisc
from quarticsignedequalnorm import B as GRID, q, r, add, le, RUN, Cuts, verify

LOW = {
    (8,12,24):(10,100,100),
    (8,16,16):(10,100,100),
    (5,8,40):(0,0,100),
    (5,12,60):(0,100,500),
    (5,24,120):(100,4000,4000),
    (5,13,65):(0,1000,4000),
    (5,17,85):(500,4000,8000),
    (5,21,105):(2000,8000,8000),
    (5,20,20):(0,100,100),
    (5,40,40):(100,500,500),
    (5,15,15):(0,100,100)
}
# Field, involution (zero-based among nonprincipal entries), improved
# lower bounds for q,r, and upper bound for 100*t.
SMALL=[
    ((5,8,40),0,(0,500,500),(10000,500,10000),45),
    ((5,8,40),1,(3000,0,2000),(1000,10000,10000),71),
    ((5,12,60),0,(0,3000,3000),(10000,5000,10000),45),
    ((5,13,65),0,(0,5000,5000),(10000,10000,10000),45),
    ((5,20,20),0,(0,500,500),(10000,3000,3000),45),
    ((5,15,15),0,(0,3000,3000),(10000,10000,10000),45)
]
DATA=Path(__file__).with_suffix('.json')
def bounds(find=False):
    if find:from quarticsignedequalnorm_find import Oracle
    data=[] if find else json.loads(DATA.read_text())
    assert set(LOW)==set(RUN)
    j=0
    for ds,L in LOW.items():
        C=Cuts(ds)
        if find:O=Oracle(C)
        tests=[(q[i],v) for i,v in enumerate(L) if v]
        if ds==(5,8,40):tests.append((add(q[0],q[1]),200))
        for a,v in tests:
            extra=[le(a,v*GRID//100000)]
            if find:data.append(O.certificate(extra,(),()))
            assert data[j] and verify(C,data[j],extra,(),()),(ds,v)
            j+=1
    assert {(ds,i) for ds,L in LOW.items() for i,v in enumerate(L) if not v} == {(ds,i) for ds,i,*_ in SMALL}
    for ds,i,A,B,top in SMALL:
        assert ds[i] in (5,8)
        assert (top*100-3)**2*ds[i] > 10000**2*gcd(ds[i],4)
        C=Cuts(ds)
        if find:O=Oracle(C)
        for arr,caps in ((q,A),(r,B)):
            for W,v in zip(arr,caps):
                if not v:continue
                extra=[le(q[i],GRID//10000),le(W,v*GRID//100000)]
                if find:data.append(O.certificate(extra,(),()))
                assert data[j] and verify(C,data[j],extra,(),()),(ds,i,v)
                j+=1
    assert j==len(data)
    if find:DATA.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('lower bounds',j,flush=True)

def cap(ds,lim,low):
    U=[(100000+v-1)//v if v else lim for v in low]
    L,S,_=sorted(U,reverse=True)
    if ds==(5,8,40) and lim==10000:S=min(S,1000)
    A=(2*L+4)//5;B=(2*S+4)//5
    return (A*B)**42,S,L,U

def invtraces(K,U,a):
    return tuple(K.mul(a,K.orbit(U[i])[i if not K.cyclic or i==1 else 5-i])[0] for i in (1,2,3))

def point(x,extra):
    g=gcd(x,*extra)
    return x//g,tuple(t//g for t in extra),g

def extended(K,U,a):
    X=invtraces(K,U,a)
    X+=tuple(K.mul(a,K.mul(u,v))[0] for u,v in combinations(U[1:],2))
    X+=tuple(K.mul(a,K.mul(K.mul(u,v),w))[0] for u,v,w in combinations_with_replacement(U[1:],3))
    return point(a[0],X)

def height(n,a):
    return a[0]**4//(256*n**3)

def ceil(x,y):
    return (x+y-1)//y

def root4(n):
    return isqrt(isqrt(n))

def base(K,T,S,L,save,orig,c,top,j):
    # Input T is a norm bound.  Each conjugate is above one.
    lo,hi=(8,top) if orig else (100-top,92)
    inv=[(100000+v-1)//v for v in save] if not orig else save
    for W,n in rays(K,T,S,L):
        c['generated']+=1
        if n>T:continue
        a=K.adjugate(W)
        k0=max(1,ceil(100*a[0],4*n*hi))
        k1=min((100*a[0])//(4*n*lo),root4(T//n))
        if k1<k0 or k1*W[0]<4*10**16:continue
        if n*k1**4<(10**18 if orig else 10**17):continue
        if any(K.sign(minus(W,X))<=0 for X in K.orbit(W)[1:]):continue
        if any(K.sign(minus(scale(ONE,u),scale(X,k0)))<0 for u,X in zip(inv,K.orbit(W)[1:])):continue
        if sum(K.sign(minus(scale(ONE,S),scale(X,k0)))<0 for X in K.orbit(W)[1:])>1:continue
        if orig and j is not None and K.sign(minus(scale(K.orbit(W)[j+1],k1),scale(ONE,10000)))<0:continue
        C=fourier_num(K,a)
        if any(g*x>32*gcd(g,4)*n*n*k1*k1 for g,x in zip(K.ds,C)):continue
        c['scale']+=1
        U=galois_units(K,W,a,n)
        X=invtraces(K,U,a)
        sig=point(a[0],X)
        yield W,n,a,k0,k1,U,C,sig

def full(K,lim,c,low,top,j):
    T,S,L,inv=cap(K.ds,lim,low)
    for row in base(K,T,S,L,inv,True,c,top,j):
        W,n,a,k0,k1,U,C,(A,X,g)=row
        disc=gdisc(K,U)
        assert disc%K.disc==0
        assert g**4%(256*n**3)==0
        G=gcd(disc//K.disc,g**4//(256*n**3))
        if G<4:continue
        # Remainder constraints from signed matching.
        c['order']+=1
        k1=min(k1,root4(disc**6*(G-1)**4//n))
        if k1<k0:continue
        Hmin=max(4,2+root4((n*k0**4-1)//(disc**6)))
        c['height']+=1
        yield (W,n,a,k0,k1,U,C,(A,X,g)),G,disc,Hmin

def check(K,E,F,G,disc,cache,c):
    W,n,a,k0,k1,U,C,(A,X,g)=E
    V,m,b,l0,l1,Z,D,(B,Y,h)=F
    c['pairs']+=1
    e=gcd(B*X[0]-A*Y[0],B*X[1]-A*Y[1])
    if 0<e<A+B:return
    e=gcd(e,B*X[2]-A*Y[2])
    if 0<e<A+B:return
    if W==V and A>1:return
    c['pre']+=1
    if W not in cache:cache[W]=extended(K,U,a)
    if V not in cache:cache[V]=extended(K,Z,b)
    A,X,g=cache[W];B,Y,h=cache[V]
    L=gcd(*(B*x-A*y for x,y in zip(X,Y)))
    if 0<L<A+B:return
    c['extended']+=1
    def length(k,l):
        if not k0<=k<=k1 or not l0<=l<=l1 or k%l:return
        H,r=divmod(n*(k//l)**4,m)
        if r or H<=1 or G%H or isqrt(H)**2!=H:return
        if disc**6*(H-1)**4%(n*k**4):return
        if (n*k**4)%K.disc or (m*l**4)%K.disc:return
        c['match']+=1
        if any(t*(x*(m*l)**2+y*(n*k)**2)>32*gcd(t,4)*(n*k*m*l)**2
               for t,x,y in zip(K.ds,C,D)):return
        c['modes']+=1
        if any((g*x*m*l+h*y*n*k)%(4*n*k*m*l) for x,y in zip(X,Y)):return
        c['survive']+=1
        print('survivor',K.ds,W,n,k,V,m,l,H,flush=True)
    d0=ceil(k0,l1);d1=min(k1//l0,root4(G*m//n))
    if d0>d1:return
    if not L:
        if A!=1 or B!=1:return
    else:
        f=gcd(A,B)
        assert L%f==0
        step=B//f
        x0=(pow(A//f,-1,step)*(L//f))%step or step
        if x0*A>=L:return
        if ((L-1)//A-x0)//step<=d1-d0:
            for x in range(x0,(L-1)//A+1,step):
                y=(L-A*x)//B
                assert x*A+y*B==L
                if g*L%(4*n*x) or h*L%(4*m*y):continue
                length(g*L//(4*n*x),h*L//(4*m*y))
            return
    for d in range(d0,d1+1):
        num=a[0]*m+d*b[0]*n
        if num%(4*m*n*d):continue
        length(num//(4*m*n),num//(4*m*n*d))

def one(ds,j,low,v,top,lim):
    K=Field(ds)
    c=Counter();f=Counter()
    w=list(full(K,lim,c,low,top,j))
    T=max((n*k1**4//4 for (_,n,_,_,k1,*_),*__ in w),default=0)
    if T<10**17:
        print(ds,dict(c),'no F',flush=True)
        return c,f
    L,S,_=sorted([ceil(100000,x) for x in v],reverse=True)
    F=[]
    for row in base(K,T,S,L,v,False,f,top,j):
        _,m,b,*_=row
        F.append((height(m,b),row))
    F.sort();keys=[x[0] for x in F];cache={}
    print(ds,'raw',dict(c),dict(f),flush=True)
    for E,G,disc,Hmin in w:
        W,n,a,k0,k1,*_=E
        u=height(n,a)
        lower=max(0,u*(100-top)**4//(G*top**4)-1)
        upper=(u+1)*12**4//Hmin
        for j in range(bisect_left(keys,lower),bisect_right(keys,upper)):
            check(K,E,F[j][1],G,disc,cache,c)
    print(ds,dict(c),dict(f),flush=True)
    return c,f

def run(find=False):
    bounds(find)
    for group in [[(ds,None,LOW[ds],RUN[ds][0],RUN[ds][2]+1) for ds in LOW],SMALL]:
        root=Counter();comp=Counter()
        for ds,j,low,v,top in group:
            x,y=one(ds,j,low,v,top,10000 if j is None else 10**16)
            root.update(x);comp.update(y)
        print('E',dict(root),'F',dict(comp))
        assert root['survive']==0

if __name__=='__main__':
    run('--find' in sys.argv)
