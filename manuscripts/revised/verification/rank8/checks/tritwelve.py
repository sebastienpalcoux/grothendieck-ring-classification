"""Two fixed simples. The negative twelve is shared and the six missed."""
from math import isqrt, gcd, lcm
from fractions import Fraction as Q
from functools import cache
from collections import Counter
from tritails import val
from tworanges import root
from tritwo import upper
from twoextra import seq, modes, square
from twoforms import fundamental, ord2
from trimove import rho
from tristatic import fundamentalpair, fundamentalunit, fieldrange, sf as part
from triplane import frames, products, dimensions


@cache
def values(a,f):
    if f%2:
        return (1,) if a==1 else ()
    if f%4:
        return ()
    return tuple(b for b in val(f,8) if a==2 or 5*b*b<=5*f-12)


@cache
def caps(c):
    u=root(Q(1,c))
    return tuple((j,z*u) for j,z in modes(c) if j>=0)


def long_tail():
    e=Q(9,500)
    for a in (1,2):
        for f in range(5,500):
            for l in range(6,312,12):
                s=Q(1,2)-Q(1,f)-Q(1,l)
                x=1+l//6
                for b in values(a,f):
                    q=1-Q(b,f)-Q(x,l)
                    m=8-Q(b*b,f)-Q(x*x,l)
                    d=max(0,abs(q)-e)**2
                    if d>m*s or d+Q((4-a)*b*b,f*f)+Q(2*x*x,l*l)>1:
                        continue
                    for c in (5,8,12,13,17):
                        if c*(s-Q(1,1000))**2>1:continue
                        if all(j*s+q<=z+e for j,z in caps(c)):
                            yield a,f,l,b,c


def indices():
    for c in range(5,91):
        if not fundamental(c):continue
        step=3 if seq(c)[1][0]%2 else 1
        j,E=max(modes(c))
        for i in range(step,18,step):
            t,B,C=seq(c)[i]
            r=rho(t)
            v=1/r+1/rho(seq(c)[i+step][0])
            bound=root(2*E*E/(c*r))+4*root(Q(1,t-2))
            if c>9*v or j*Q(1,3)+Q(2,3)>bound:break
            for l in range(6,312,12):
                a=Q(1,2)-Q(1,l)
                for N in {1,seq(c)[1][1]}:
                    if not square(2*l*B*N):continue
                    if c*a*a>v:continue
                    if j*a+Q(5,6)-Q(1,l)>bound:continue
                    yield c,i,l,N
        else:raise AssertionError


def moving():
    for c,i,l,N in indices():
        t,B,C=seq(c)[i]
        n=next(j for j in range(i+1,i+7) if seq(c)[j][1]==N and
               (seq(c)[1][0]%2==0 or j%3==0))
        T=seq(c)[n][0]
        x=1+l//6
        for k in range(2,200*C,2):
            if k*k*B%c or k*B*C%c:continue
            r=Q(C,k)
            s=Q(1,2)-Q(1,l)-r
            if s<=0 or c*(s*s*rho(T)+r*r*rho(t))>1:continue
            L=lcm(12,k,l)
            p=min(s/T,2/(N*L*L*s))
            high=upper(c,s,p)
            R=8-Q(x*x,l)
            if R<0 or 1-Q(x,l)-root(R*r)>high:continue
            for y in range(-isqrt(R*k*B*C//c),isqrt(R*k*B*C//c)+1):
                # y in (b+y sqrt(c))/2
                d=isqrt((t-2)*B//c)
                g=Q(c*d*y,B)
                m=Q(c*y*y,B*k*k)
                u=isqrt((R*r-m)*4*k*k//1) if R*r>=m else -1
                if u<0:continue
                for b in range((g-u)//C,(g+u)//C+1):
                    if b%2 or (b*b-c*y*y)%8:continue
                    U=(C*b-g)/(2*k)
                    q=1-Q(x,l)-U
                    L1=s*s+Q(2,l*l)+2*r*r*Q(t,t+2)+Q(1,4)
                    if q>high or q+s<3*L1-Q(9,10):continue
                    if q*q+U*U+Q(2*x*x,l*l)>1:continue
                    W=s*(R-(U*U+m)/r)-q*q
                    if square(W*c*N):yield c,i,l,N,k,b,y,W



def denominators():
    # First small h, then squareclasses in the interval starting at 200.
    for a in (1,2):
        for f in range(5,500):
            if not values(a,f):continue
            for l in range(6,312,12):
                x=1+l//6
                if x*x>8*l:continue
                for h in range(8 if a==1 else f,200,4):
                    yield a,f,l,h
                s=Q(1,2)-Q(1,f)-Q(1,l)-Q(1,200)
                d=1-Q(x,l)-Q(max(values(a,f)),f)-root(Q(8,200))
                if all(d>upper(c,s,Q(16,200**2)) for c in (5,8,13,17)):continue
                cap=int(1/(s*s-Q(4,200**2)))
                assert cap<=100
                parts=set()
                for c in fieldrange(cap):
                    for N in fundamentalpair(c):
                        parts.add(part(2*c*N*f*l))
                if a==2 and f>=200:yield a,f,l,f
                for m in parts:
                    for z in range(1+isqrt(199//(4*m)),1+isqrt(29999//(4*m))):
                        h=4*m*z*z
                        if a==1 or h>f:yield a,f,l,h


def spectra():
    for a,f,l,h in denominators():
        L=lcm(12,f,l,h)
        A=L//2-L//f-L//l-L//h
        if A<=0 or 4%gcd(A,L) or ord2(L)>=3 and A%4==0:continue
        if 5*(A*A-4)>L*L:continue
        cap=5*L*L//(A*A)
        if A>2:cap=min(cap,L*L//(A*A-4))
        d=part(2*part(f)*part(l)*part(h))
        for c in range(5,cap+1):
            if not fundamental(c):continue
            if l==6 and c%3==2 and h!=f and (f%3 or f==12):continue
            if not(a==2 and f==h) and c%d:continue
            t=fundamentalunit(c)
            if c*A*A*(t-2)>L*L*(t+2):continue
            for N in set(fundamentalpair(c)):
                if c*(N*A*A-4)>L*L*N or gcd(N,L//(L&-L))!=1:continue
                if not(a==2 and f==h) and not square(c*N*d):continue
                yield a,c,N,f,l,h


@cache
def first(c,N):
    t=fundamentalunit(c)
    T=[2,t]
    for i in range(1,13):
        T.append(t*T[-1]-T[-2])
        if T[i]%12==2 and (not t%2 or i%3==0) and (T[i]+2)%N==0 and square((T[i]+2)//N):return T[i]
    return None


def moments(z):
    a,c,N,f,l,h=z
    T=first(c,N)
    if T is None:return
    L=lcm(12,f,l,h)
    s=Q(1,2)-Q(1,f)-Q(1,l)-Q(1,h)
    if c*s*s*rho(T)>1:return
    x=1+l//6
    L1=s*s+Q(2,f*f)+Q(2,l*l)+Q(2,h*h)+Q(7,36)
    L1+=(Q(5,12)-Q(1,f))**2 if a==1 else Q(1,18)
    r=Q(1,6+2*a)
    if L1+r>=1:return
    lo=max(3*L1-1+r-s,-3+4*s+8*r+2*(1-2*r-s)**2/(1-r-L1),
           (Q(5,26) if a==1 else Q(1,5))-2*s)
    p=min(s/T,2/(s*L*L*N))
    hi=upper(c,s,p)
    if lo>hi:return
    R=8-Q(x*x,l)
    u=1-Q(x,l)
    def pairs():
        if f==h and a==2:
            for j in range(0,isqrt(16*f)+1,2):
                yield Q(j,2),Q(j,2)
                if j:yield -Q(j,2),-Q(j,2)
        else:
            for b in values(a,f):
                m=R-Q(b*b,f)
                if m<0:continue
                if u-Q(b,f)-root(m/h)>hi:continue
                for y in val(h,8):
                    yield b,y
    for b,y in pairs():
        q=u-b*Q(1,f)-y*Q(1,h)
        if q>hi or q<lo:continue
        t=q*q+(4-a)*b*b*Q(1,f*f)+2*y*y*Q(1,h*h)+Q(2*x*x,l*l)
        if t>1:continue
        for d in ((0,) if a==1 else (0,2)):
            W=s*(R-d-b*b*Q(1,f)-y*y*Q(1,h))-q*q
            if W<0:continue
            if (f!=h or a==1 or d) and not square(W*c*N):continue
            if d and f!=h:continue
            yield b,y,d



def tables(z):
    a,c,N,f,l,h=z
    yield from frames(f,l,h,1)
    if a!=2 or f!=h:return
    m=part(2*c*N*l)
    for d in (m,-m):
        if d==1:continue
        if d%4!=1:d*=4
        if (2*f)%d:continue
        for F in frames(l,f,f,d):
            if d<0:
                V=F[0]
                q=V[1][3]
                if q[:3]!=(0,0,0) or q[3]!=-q[4]:continue
            yield F


def solve(counts):
    for z in spectra():
        counts['spectra']+=1
        if not any(moments(z)):continue
        counts['moments']+=1
        a,c,B,f,l,h=z
        L=lcm(12,f,l,h)
        s=Q(1,2)-Q(1,f)-Q(1,l)-Q(1,h)
        for V,H,v,N,Delta in tables(z):
            if not square(Delta*c*B):continue
            counts['planes']+=1
            out=products(V,s,H,v,N,True)
            if not out:continue
            counts['products']+=1
            for n,k,r,tr,nm in dimensions(c,B,L,s,V,H,v,N,Delta,out,counts):
                if (seq(c)[1][0]%2 and n%3) or Delta*r*r%(4*L):continue
                yield z,n,k,V,tr,nm


def run():
    tail=sorted(long_tail())
    assert tail==[(1,8,6,2,5),(2,8,6,2,5),(2,12,6,4,5),
                  (2,20,6,12,5),(2,20,6,12,8)]
    print("Shared twelve, long tail",tail)
    M=sorted(indices())
    print("Shared twelve, moving indices",M)
    assert len(M)==9 and not list(moving())
    counts=Counter()
    data=set()
    for z,n,k,V,tr,nm in solve(counts):
        a,c,B,f,l,h=z
        assert a==2 and (f,l,h)==(12,6,12)
        assert len(V)==2 and abs(V[1][1]) in (3,12)
        if c==13:
            assert V[1][2][1] in (-2,2) and V[1][2][2]==0
            assert abs(V[1][2][3])==abs(V[1][2][4])==2
            assert set(moments(z))=={(3,3,0)}
        data.add((c,n,k,B))
    print("Shared twelve, static",sorted(counts.items()))
    print("Shared twelve, final",sorted(data))
    assert data=={(13,3,60,13),(40,1,12,10)}


if __name__=='__main__':
    run()
