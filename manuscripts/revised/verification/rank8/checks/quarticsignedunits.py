"""The signed order with rational supplementary codegrees, small pair at an involution."""
from bisect import bisect_left,bisect_right
from functools import cache
from math import gcd,isqrt
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
from quartic_field import (Field, ONE, conjugate, plus, positive_pell,
                           quadratic_rays, relative_generator, rotate, square_root)
from quarticsignedrows import fields
from quarticsignedheight import logarithm


def parts(L):
    for d in (8,5):
        for m in (2,1):
            rows=[]
            for v in L:
                if v[0]!=d or v[1]==v[2]:
                    continue
                # The possible primitive norms in each quadratic subfield
                # are one (even power) and the norm for the first power.
                norm=[quadratic_rays(g,10**12,1)[1][0] for g in v]
                assert all(k>1 for k in norm)
                if m==2 and set(norm)!={2}:
                    continue
                rows.append(v)
            if not rows:
                continue
            ds=sorted({x for v in rows for x in v})
            text=[(len(ds),len(rows))]
            for g in ds:
                a,b=next(positive_pell(g,10**12))
                _,u,v,_=quadratic_rays(g,10**12,1)[1]
                if m==1:u,v=a,b
                text.append((g,m,u,v,a,b))
            yield text+rows


def reduce_units(L):
    tables=list(parts(L))
    text=str(len(tables))+'\n'
    for table in tables:
        text+=''.join(' '.join(map(str,row))+'\n' for row in table)
    with TemporaryDirectory() as temp:
        binary=Path(temp)/'quarticsignedunits'
        execute([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                 str(Path(__file__).with_suffix('.cc')),'-o',str(binary),
                 '-lgmpxx','-lgmp'],check=True)
        r=execute([str(binary)],input=text,stdout=PIPE,text=True,check=True)
    actual={}
    for line in r.stdout.splitlines():
        if line.startswith('first mode'):
            d,m,total,top=map(int,line.split()[2:])
            print('Quadratic field, primitive norm, traces, maximum bit length',d,m,total,top)
        else:
            i,b,c,count,high,n=map(int,line.split())
            assert i==d and high>0
            actual[d,b,c,m]=(count,n)
    expect=sorted(tuple(row)+(table[1][1],) for table in tables for row in table if len(row)==3)
    assert sorted(actual)==expect
    return actual


@cache
def tab(d,m,n):
   u,v=next(positive_pell(d,10**12))
   if m==2:
        _,a,b,_=quadratic_rays(d,10**12,1)[1]
   else:a,b=u,v
   L=[]
   while a.bit_length()<=n:
        L.append((a,b))
        a,b=(a*u+d*b*v)//2,(a*v+b*u)//2
   return L

def test(X,Y,Z,D,m):
    a,b=X; c,h=Y; e,f=Z
    v=2*((c*c-2*m)*(e*e-2*m)-4*m*m)+(c+e)*((c*e-4*m)*a-isqrt(D)*b*h*f)
    n=2*m*(4*m+c*e+a*(c+e))
    return n//gcd(n,v)
def filt(d,b,c,m,n):
    A=tab(d,m,n);B=tab(b,m,n);C=tab(c,m,n)
    def local(B,C):
        l=[]
        for X in B:
            for Y in C[bisect_left(C,(X[0]//1200,)):bisect_right(C,(1200*X[0]+1,))]:
                l.append((X,Y,gcd(X[1],Y[1])))
        return l
    counts=[0,0]
    D=d*b*c
    scale=2000*D
    l=local(B,C)
    for (a,g) in A:
        if a<10**17:continue
        M=a//10**16
        h={}
        def pair(X):return h[X] if X in h else h.setdefault(X,gcd(g,X))
        for X,Y,cost in l:
            if X[0]>M:break
            if Y[0]>M:continue
            counts[0]+=1
            u=scale*cost*pair(X[1])*pair(Y[1])
            if a>u*u:continue
            counts[1]+=1
            assert test((a,g),X,Y,D,m)>660
    return counts


def rel(K):
    u=relative_generator(K.ds)
    L=K.floor_quadratic(plus(u,conjugate(u)))-1
    assert L>=2
    bound=0;v=1;H=10**6610
    while v*L<=H:
        v*=L;bound+=1
    a,A=logarithm(K,u)
    b,B=logarithm(K,rotate(u))
    assert a>0 and a>=max(-b,B)
    rmax=8192*15
    ymin=8192*26
    ymax=8192*H.bit_length()
    p,q,j=ONE,rotate(u),0
    for i in range(bound+1):
        lo,hi=i*b-rmax,i*B+rmax
        kmin=max(-bound,min(lo//a,lo//A))
        kmax=min(bound,max(hi//a,hi//A))
        for k in range(kmin,kmax+1):
            if i*A+max(k*b,k*B)<ymin or i*a+min(k*b,k*B)>ymax:continue
            while j<k:p=K.mul(p,q);j+=1
            while j>k:p=K.mul(p,conjugate(q));j-=1
            yield p
        p=K.mul(p,u)
def cyclic(K):
    count=0;top=0; ls=[]
    for R in rel(K):
        count+=1;g=gcd(R[2],R[3])
        if not g:continue
        t=(1500*(K.diagonal[2]*g)**3)**4
        if t*16<10**40*R[0] or t<10**48:continue
        top=max(top,t.bit_length())
        ls.append((R,t))
    return count,ls


def red(K,R,cap):
    d=K.d
    a,b,_,_=R
    a+=16
    c=a*a-d*b*b
    assert c>0
    for m,u,v,h in quadratic_rays(d,cap,1):
       if h<10**34: continue
       D=square_root(m*c)
       if not D:continue
       z=u*a-d*b*v
       ab=a*(2*D+z)-d*b*(v*a-b*u)
       y=8*(2*D+z)
       if y//gcd(y,ab)<=660:
          yield h,y//gcd(y,ab)


def run():
    L=fields()
    limits=reduce_units(L)
    a=b=c=0
    for key,(r,n) in limits.items():
        v,w=filt(*key,n)
        a+=r
        b+=v
        c+=w
    print('Biquadratic cases, paired traces, triples, before trace test',
          len(limits),a,b,c)
    a=b=0
    last=[]
    for ds,ts in L.items():
        if ds[1]!=ds[2]:continue
        K=Field(ds)
        count,pairs=cyclic(K)
        a+=count
        b+=len(pairs)
        for R,cap in pairs:
            for h,v in red(K,R,cap):
                last.append((ds,v))
                assert all(t.numerator%v for t in ts)
    print('Cyclic relative units and norm test',a,b,last)


if __name__=='__main__':
    run()
