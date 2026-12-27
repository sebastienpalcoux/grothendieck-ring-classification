"""Positive quartic case above 10^200, third rotation and large supplements."""
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from math import gcd, isqrt
from itertools import product
from quartic_field import quadratic_rays
from quartic import root
from quarticbound import fields, viable
from octic import data, mult, quadratic, cyclic
from octthird import phase, joint, R

ERR=Q(1,10**7)
S2=((1,0),(0,1),(1,1),(1,-1),(2,1),(2,-1),(3,1),(4,1),(5,1))
S3=((20,20),(25,20),(28,20),(30,20),(36,18),(40,18),
    (50,16),(60,20),(80,20),(100,40))


def chars(A):
    return (*data(A),phase(A))


@cache
def high():
    ds={K.ds for K in fields() if viable(K.ds,Q(1,10**20))}
    L=[]
    for a,b,c in sorted(ds):
        if b!=c:
            L.append(tuple(chars(quadratic(d)) for d in (a,b,c)))
    for A in cyclic(4):
        a=data(mult({},A,2))[0]
        b=data(A)[0]
        if (a,b,b) in ds:
            L.append((chars(quadratic(a)),chars(A),chars(mult({},A,3))))
    assert len(L)==209
    return tuple(L)


@cache
def H2(ch,l,m):
    d,t,u=ch
    if d%2==0:
        return Q(max(l*l,4*m*m),d)
    if t in (2,6):
        return Q(l*l+m*m,d)
    z=m if t==0 else -m
    return Q(max((l+z)**2,(Q(-l,2)+z)**2,m*m),d)


@cache
def prices(ph):
    return [(a,b,Q(sum(joint(*e,a,b,20) for e in ph),20*R))
            for a,b in S3]


@cache
def price2(ph,d=0):
    i=[q[0] for q in ph].index(d) if d else -1
    return [(l,m,ERR+sum(root(H2(q,l,m)) for j,q in enumerate(ph) if i!=j),
             H2(ph[i],l,m) if d else Q(0)) for l,m in S2]


def planes(L):
    return ((-1,-1,4*L-1),(-5,-3,12*L-3),(5,-2,-2),(1,Q(1,2),-Q(1,2)))


def moment_box(lo,hi,q0,err,L):
    if 2*L>1+hi or hi<Q(1,4) or lo>Q(4,5):
        return
    low=max(2*lo-1,1-2*hi,3*L-1-hi,4*lo-3+2*(1-hi)**2/(1-L),q0-err)
    top=min(1,q0+err)
    if low<=top:
        return lo,hi,low,top,L


def feasible(ph,box,g,d=0,x=0,y=0):
    lo,hi,ql,qh,L=box
    for l,m,c,r in price2(ph,d):
        w=r-2*d*(l*x+m*y)**2
        if w<0 or l*lo+min(m*ql,m*qh)>c+root(w):
            return False
    for a,b,h in prices(ph):
        for i,j,k in planes(L):
            t=Q(a,20)+i
            u=Q(b,20)+j
            if min(t*lo,t*hi)+min(u*ql,u*qh)+k-h>Q(4,g)+ERR:
                return False
    return True


# Two rational positions f,g left after setting two large entries aside.
@cache
def indicators(f,m):
    if f%2:
        return [m]
    b=isqrt(8*m*f)
    return [t for t in range(-b,b+1) if t%2==0
            and 16*t*t+(m*f-4*t)**2<=4*m*f*f]


@cache
def short_fields(lo):
    return [ph for ph in high()
            if all(l*lo<=v+ERR for l,m,v,r in price2(ph) if m>=0)]


def two_rational():
    n=0
    for f in range(4,20):
        for g in range(f,121):
            if f==g==5:
                continue
            # The last bin covers g >= 120.
            s=1-Q(1,f)-Q(1,g)-Q(2,10000)
            h=1-Q(1,f)-(Q(1,g) if g<120 else 0)
            L=s*s+Q(4,f*f)+(Q(4,g*g) if g<120 else 0)
            r=Q(2,10000)+(Q(1,g) if g==120 else 0)
            if not moment_box(s,h,1,1,L):
                continue
            err=root(8*r)
            vals={Q(a,f)+(Q(b,g) if g<120 else 0)
                  for a,b in product(indicators(f,1),indicators(g,1) if g<120 else [0])}
            if f==g and f!=4:
                vals.update(Q(a,f) for a in indicators(f,2))
            for q in sorted(vals):
                box=moment_box(s,h,1-q,err,L)
                if box:
                    n+=1
                    for ph in short_fields(s):
                        if feasible(ph,box,8 if 6 in (f,g) else 7):
                            raise AssertionError((f,g,q,ph,box))
    return n


# Smaller quadratic pair (T +- B sqrt(d))/2, norm N and
# indicator evaluations (a +- b sqrt(d))/2.
def smaller(d,cap):
    for n,X,Y,r in quadratic_rays(d,cap+1,1):
        if not Y:
            continue
        for m in range(1,1+min(2*cap//X,10000*X//(1999*n))):
            T,B,N=m*X,m*Y,n*m*m
            if T<2*d or T%d or 4*N<5*T or (2*cap-T)**2<d*B*B:
                continue
            if 2*d*d*B*B>N*N:
                continue
            yield T,B,N


def pair_indicators(d,T,B,N):
    # Parseval bounds apply also when the lower bound for T/N changes.
    cap=isqrt(8*T//d)
    for a in range(-isqrt(8*T),isqrt(8*T)+1):
        for b in range(-cap,cap+1):
            if T*(a*a+d*b*b)-2*d*a*b*B>32*N:
                continue
            u=a*T-d*B*b
            if 4*u*u+(2*N-2*u)**2>8*N*N:
                continue
            if d*d*(b*T-a*B)**2>2*N*N*gcd(4,d):
                continue
            yield a,b,Q(u,2*N),Q(a*B-b*T,2*N)


def one_pair():
    C=Counter()
    for d in sorted({ph[i][0] for ph in high() for i in range(3)
                     if i==0 or ph[1][0]!=ph[2][0]}):
        if d>64:
            continue
        subset=[ph for ph in high() if ph[0][0]==d or
                (ph[1][0]!=ph[2][0] and d in (ph[1][0],ph[2][0]))]
        for T,B,N in smaller(d,2000):
            t=Q(T,N)
            hi=1-t
            lo=hi-Q(2,10**8)
            L=lo*lo+2*t*t
            if not moment_box(lo,hi,1,1,L):
                continue
            x=Q(B,N)
            grp=[ph for ph in subset if all(r>=2*d*(l*x)**2
                and l*lo<=c+root(r-2*d*(l*x)**2)
                for l,m,c,r in price2(ph,d) if m==0)]
            if not grp:
                continue
            C['pairs']+=1
            for a,b,v,y in pair_indicators(d,T,B,N):
                box=moment_box(lo,hi,1-v,Q(1,2500),L)
                if not box:
                    continue
                C['indicators']+=1
                for ph in grp:
                    if feasible(ph,box,8 if T==3*d else 7,d,x,y):
                        raise AssertionError((d,T,B,a,b,ph,box))
    return C


def split_at_two():
    keep=[]
    for ph in high():
        ds=tuple(t[0] for t in ph)
        quad=ds if ds[1]!=ds[2] else ds[:1]
        if any(d%8==1 for d in quad):
            if sum(root(H2(q,2,1)) for q in ph)+ERR>=Q(13,8):
                assert Q(sum(joint(*q,1,2,1) for q in ph),R)<Q(1975,1000)
                keep.append(ds)
    assert set(keep)=={(5,13,65),(5,17,85),(17,17,17)}
    return len(keep)


def run():
    for ph in high():
        t=[root(H2(q,4,1)) for q in ph]
        assert sum(t)<Q(3471,1000)
        assert sum(t)+(root(Q(3,2))-1)*max(t)<Q(19,5)
    n=two_rational()
    C=one_pair()
    print("Quartic third, rational boxes",n)
    print("  smaller pairs and indicator vectors",C["pairs"],C["indicators"])
    print("  split fields for repeated fours",split_at_two())
    assert (n,C["pairs"],C["indicators"])==(1781,35,4369)


if __name__=='__main__':
    run()
