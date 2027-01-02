"""Independent arithmetic audit of §12.6 up to the two base sets.
Enumerate integer traces first, recover quadratic conductors by a
squarefree sieve. Generate scales using the signed mass, working with
K=k_I rather than scanning k in steps of an ambient modulus. Keep all
integer tests exact. The archived generator is used only for comparison.
"""
import sys
from pathlib import Path
from math import gcd,isqrt,lcm,prod
from functools import lru_cache,cache
from collections import Counter
from itertools import combinations_with_replacement,product
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Assertions required")
BASE=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/'baseline'/'arithmetic_certificate'))
import uniform_quadratic as ref
def square(a):return a>=0 and isqrt(a)**2==a
def root(a):
    assert square(a)
    return isqrt(a)
def sieve():
    N=680**2+4
    sf=list(range(N+1))
    # Cancel all prime squares. After smaller squares have been cancelled,
    # repeated cancellation using composite i has no effect.
    for i in range(2,isqrt(N)+1):
        j=i*i
        for x in range(j,N+1,j):
            while sf[x]%j==0:sf[x]//=j
    for t in range(3,N-1):
        r,s=sf[t-2],sf[t+2]
        z=r*s//gcd(r,s)**2
        if z==1:continue
        c=z if z%4==1 else 4*z
        if c<=2150 and c*(t-1)<=5*680**2*gcd(2,c):
            yield c,t,s
def factor(n):
    assert n>0
    p=2
    while p*p<=n:
        if n%p==0:
            a=0
            while n%p==0:n//=p;a+=1
            yield p,a
        p+=1+(p%2)
    if n>1:yield n,1
@lru_cache(maxsize=12000)
def divs(n):
    out=[1]
    for p,e in factor(n):
        out=[x*p**a for x in out for a in range(e+1)]
    return tuple(sorted(out))
@lru_cache(maxsize=30000)
def rd(x,g,h):
    # Enumerate r from both divisibilities. In case h=0 the second is vacuous.
    return tuple(sorted({a*b for b in range(1,x+1) if not h%b for a in divs(g)}))
@cache
def tables(c,t,b):
    T=[2,t]
    while T[-1]<10**76:T.append(t*T[-1]-T[-2])
    B=[1 if j%2==0 else b for j in range(len(T))]
    C=[root((x+2)//y) for x,y in zip(T,B)]
    assert all(x+2==y*z*z for x,y,z in zip(T,B,C))
    F=[(x-2)*z for x,z in zip(T,C)]
    return T,B,C,F
def candidates(c,t,b):
    T,B,C,F=tables(c,t,b)
    # d is the square of the difference. Use all algebraic integer
    # norms a<680 whose signed and ordinary scales have an integer ratio.
    for gap,u in enumerate(T[1:],1):
        if u>=680**2+2:break
        for a in range(1,min(679,(680**2-1)//(u-2),u-1)+1):
            if a*a+1>=u*a:continue
            d=a*(u-2)
            if d%c or not square(d//c) or not square(d+4*a):continue
            for n in range(gap,len(T)):
                e=n-gap
                if T[n]>=10**75:break
                if C[e]>=10**33:continue
                qq,r=divmod(a*B[n],B[e])
                if r or not square(qq):continue
                q=isqrt(qq)
                if q*B[e]%B[n] or q*C[n]>=340*C[e]:continue
                if c*(T[n]-2)*qq>=gcd(c,2)*B[n]*(340*C[e])**2:continue
                yield n,e,q,d
def step(c,b,C):
    # First positive scale whose norm and trace are divisible by c
    return next(d for d in divs(c) if not (b*d*d)%c and not (C*b*d)%c)
def base_sets(c,t,b):
    T,B,C,F=tables(c,t,b)
    st=[step(c,a,x) for a,x in zip(B,C)]
    small=set()
    large=set()
    for n,e,q,d in candidates(c,t,b):
        Dmin=q*C[n]+1
        cap=340*C[e]-1
        d2=c*q*q*(T[n]-2)
        e2=c*(T[e]-2)
        Dmin=max(Dmin,(8*q+B[n]*C[n]-1)//(B[n]*C[n]),
                 isqrt(d2//(gcd(c,2)*B[n])),isqrt(e2//(gcd(c,4)*B[e])),
                 isqrt((2*B[e]*d2+B[n]*e2)//(4*B[n]*B[e])))
        unit=lcm(q*st[n],st[e])
        def keep(k,which):
            if k<Dmin or k>cap or k%unit:return
            ND=(k//q)**2*B[n]
            if ND%2:return
            # Remove every common prime by gcd until stable, no exponent cap.
            a=k*k*B[e]//ND
            while a>1:
                t0=gcd(a,ND)
                if t0==1:return
                a//=t0
            if d2>B[n]*k*k*gcd(c,2) or e2>B[e]*k*k*gcd(c,4):return
            if 2*B[e]*d2+B[n]*e2>4*k*k*B[e]*B[n]:return
            which.add((n,e,q,k))
        if T[e]<=5000:
            for k in range((Dmin+unit-1)//unit*unit,cap+1,unit):keep(k,small)
            continue
        end=gcd(F[e],d//B[e],root(d*(T[e]-2)//B[e]))
        assert d%B[e]==0
        lo=max(Dmin,199*q*C[n]//100)
        if lo>4*1700**3*d*d*end*end:continue
        # One supplementary moving pair
        jmin=2 if c<=12 else 1
        for r in divs(end):
            for j in range(jmin,n):
                if r*B[e]%B[j] or C[e]+r*C[j]<=q*C[n]:continue
                m=r*r*B[e]//B[j]
                if m<=1:continue
                z=gcd(4*d*d*(m-1)//B[e],end*(T[e]-T[j]),F[e]+r*F[j])
                if z<lo:continue
                for k in divs(z):
                    if k%r==0:keep(k,large)
        # Two supplementary pairs, including a split mass with i=0
        for i in range(n):
            if c>=13:
                if T[i]>=16:break
            elif i>(3 if c==5 else 4):break
            if not i and c>=100:continue
            lim=50*C[i]
            if lo>4*lim**3*d*d*end*end:continue
            j0=max(i,jmin)
            if i:
                a,b0=(3,4) if c<=8 else (2,3)
                X=Q(T[i]+2,T[i]-2)+Q(T[j0]+2,T[j0]-2)
                R=Q(T[e]-2,T[e]+2)
                lower=Q(c*a*a,b0*b0)
                if lower>gcd(c,4)*(1/R+X):continue
                if lower>4*(1/(R+2*Q(T[n]-2,T[n]+2)*Q(q*C[n],C[e])**2)+X):continue
            # Generate j by both ends of the possible interval on C_j.
            for r in rd(lim,end,abs(T[e]-T[i])):
                h=r//gcd(r,end)
                for j in range(n-1,j0-1,-1):
                    if 50*r*C[j]<lo or r*C[j]>cap or r*B[e]%B[j]:continue
                    m=r*r*B[e]//B[j]
                    if m<=1:continue
                    z=gcd(4*d*d*(m-1)//B[e],end*(T[e]-T[j]),F[e]+r*F[j])
                    if lim*z<lo:continue
                    for l in divs(z):
                        if (j==i and l>r) or l*lim<lo or (F[e]+l*F[i])%r:continue
                        M=C[e]+r*C[j]+l*C[i]
                        if M>=cap:continue
                        # K=k/l.  M<k<=1.5M, k|total moment.
                        v=(F[e]+r*F[j])//l+F[i]
                        low=max((lo+l-1)//l,M//l+1)
                        high=min(lim,cap//l,3*M//(2*l))
                        for K in range((low+h-1)//h*h,high+1,h):
                            if v%K or K*K*B[i]%c:continue
                            k=l*K
                            if k%r or k%(k-M) or (k//r)**2*B[j]%c:continue
                            keep(k,large)
    return small,large
def fields():
    q={}
    for c,t,b in sieve():q.setdefault(c,(t,b))
    refset={f.c:f for f in ref.fields()}
    assert set(refset)==set(q)
    for c,(t,b) in sorted(q.items()):
        f=refset[c]
        assert (t,b)==(f.T[1],f.b)
        assert set(candidates(c,t,b))==set(f.parameters())
        yield f,t,b
def check():
    C=Counter()
    for f,t,b in fields():
        C['fields']+=1
        small,large=base_sets(f.c,t,b)
        C['small']+=len(small)
        C['large']+=len(large)
        for x,bl in ((small,True),(large,False)):
            z=set(ref.bases(f,bl))
            assert x==z,(f.c,bl,len(x),len(z),list(x-z)[:2],list(z-x)[:2])
    print('§12.6, independent trace and scale enumeration',dict(C))
    assert [C['small'],C['large']]==[136778,6623]
if __name__=='__main__':check()
