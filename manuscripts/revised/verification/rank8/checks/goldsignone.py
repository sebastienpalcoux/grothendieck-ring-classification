"""Two signed pairs at discriminant five. Dimension and four static slots."""
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement as reps
from math import gcd, isqrt, lcm, prod

from highpu import fundamental as disc
from signedhigh import trace_gcd
from signedone import divs, root, scales
from signedsmall import Small

f = Small(5)
T, C, B, M = f.T, f.C, f.B, f.M



def parameters(L,tt):
    assert C[-2]>4*L**3*tt**8
    for gap in range(1,len(T)-3):
        if T[gap]>4*tt**2+2:
            break
        for par in (0,1):
            be,bn=B[par],B[(par+gap)%2]
            step=bn//gcd(bn,be)
            for q in range(step,isqrt(tt*bn//be)+1,step):
                a=q*q*be//bn
                d=a*(T[gap]-2)
                if a*a+1>=a*T[gap] or d>=tt**2:
                    break
                for e in range(par,len(T)-gap,2):
                    n=e+gap
                    if n<3:
                        continue
                    U=q*C[n]
                    # At fixed gap and parity C_n/C_e increases with e.
                    if tt*C[e]*50<=100*U or 4*L**3*d**4<2*U:
                        break
                    gs=trace_gcd(d,T[e],be,C[e])
                    if 4*L**3*d*d*gs*gs>=2*U:
                        yield n,e,q,d,gs


def options(L):
    tt=2000 if L>=40 else 40000 if L%2 and L>=15 else 3000000
    # L=1 or a repeated length. The signed W-moment is integral without L.
    for n,e,q,d,gs in parameters(L,tt):
        U=q*C[n]
        O=5*q*q*(T[n]-2)//B[n]
        minK=max(2*U,isqrt(O-1)+1)
        maxK=tt*C[e]-1
        if minK>maxK:
            continue
        step=lcm(q*f.Hn[n],f.Hn[e],L)
        be=B[e]
        lmax=gcd(L*gs,M[e])
        for j in range(n-1,1,-1):
            if lmax*C[j]<=U-C[e]:
                if lmax*isqrt(T[j]+2)<=U-C[e]:
                    break
                continue
            if not j%3 and (e%3 or n%3):
                continue
            lo=(U-C[e])//C[j]+1
            hi=(maxK*65//100-C[e])//C[j]
            if lo>hi:
                continue
            K0=abs(L*gs*(T[e]-T[j]))
            if K0 and (K0<minK or K0%step):
                continue
            bj=B[j]
            ds=divs(lmax)
            for l in ds[bisect_left(ds,lo):bisect_right(ds,hi)]:
                if l*be%bj:
                    continue
                m=l*l*be//bj
                if m==1:
                    continue
                A=C[e]+l*C[j]
                if e%3 and A%(step&(-step)):
                    continue
                if j%3 and not e%3:
                    if (T[j]-1)*l*C[j]>8*maxK or (l&(-l))<(step&(-step)):
                        continue
                K=gcd(K0,4*L*d*d*(m-1)//be,M[e]+l*M[j])
                if K<minK or 100*A>65*K or K%step:
                    continue
                step1=lcm(step,l*f.H[j])
                if K%step1:
                    continue
                V=5*(T[e]-2)//be+5*l*l*(T[j]-2)//bj
                low=max(minK,isqrt(V-1)+1,(100*A+64)//65)
                if j%3 and not e%3:
                    low=max(low,((T[j]-1)*l*C[j]+7)//8)
                high=min(K,20*A,maxK)
                if L>1:
                    high=min(high,(A-U-1)*L,A*2*L//(L-4))
                if low<=high:
                    for k in scales(K,step1,low,high):
                        if e%3 and A%(k&(-k)):
                            continue
                        if j%3 and not e%3 and (k//l)%2==0:
                            continue
                        if k//l%2:
                            if ((T[j]-1)*l*C[j]>8*k or
                                O+5*l*l*(T[j]-2)//B[j]>k*k):
                                continue
                        if not pow(B[n]*(k//q),k.bit_length(),k):
                            yield n,e,j,q,l,k,A


def statics(p,L):
    n,e,j,q,l,k,A=p
    if L==1:
        lim=400 if 2000*C[e]<k else k
        m=k-A
        for g in range(5 if e%3 else 4,4*k//m+1):
            if k%g:
                continue
            u=m-k//g
            for h in range(g,3*k//u+1):
                if k%h:
                    continue
                r=u-k//h
                if r<=0:
                    continue
                for v in range(max(h,k//r+1),min(2*k//r,lim)+1):
                    if k%v:
                        continue
                    a=r-k//v
                    if k%a==0 and v<=k//a<=lim:
                        yield g,h,v,k//a
    else:
        a=k-A-2*(k//L)
        if a<=0 or a*2>k or q*C[n]>=A-(k//L):
            return
        for g in range(4,2*k//a+1):
            if k%g:
                continue
            d=a-k//g
            if d>0 and k%d==0 and k//d>=g:
                yield tuple(sorted([L,L,g,k//d]))



def dis(p,fs):
 n,e,j,q,l,k,A=p
 if e%3 and any(g&(g-1)==0 for g in fs):return False
 d=B[e]*B[j]*prod(fs)
 if fs[0]==fs[3]:return True
 ds=[1]
 for g,r in Counter(fs).items():
  if r>=2:
   ds+=[v*abs(a) for v in ds for b in divs(2*g) for a in (-b,b) if abs(a)>1 and abs(a)<=g and disc(a)]
 return any(isqrt(d*z)**2==d*z for z in ds)
def screen(p,fs):
 n,e,j,q,l,k,A=p
 t=Q(C[e],k)
 h=3*t+root(7*t*(1-t))
 if sum(2*(Q(1,2)-Q(3,b))**2 if b%2 else
           2*max(0,Q(1,2)-Q(2,b)-root(Q(8,b)))**2 for b in fs)>4*h:
    return False
 return True

def spectra():
    for L in [1]+list(range(5,400,5)):
        for p in options(L):
            for fs in statics(p,L):
                if dis(p,fs) and screen(p,fs):
                    yield L,p,fs


def active(s):
    A=[(i,k) for i,k in s if i%3]
    return len(A),sum(Q(C[i],k) for i,k in A)
def matches(p,fs):
    n,e,j,q,l,k,A=p
    S=((e,k),(j,k//l))
    a=active(S)
    t=Q(C[e],k)
    h=3*t+root(7*t*(1-t))
    for R,gs in f.ordinary(S,n,q,fs):
        if sum(5*(T[i]-2)//B[i]*(k//b)**2 for i,b in R)>k*k:continue
        if any(z==(1,2) for z in R) or R.count((1,3))>=2:continue
        if sorted([x for x in fs if x%2])!=sorted([x for x in gs if x%2]):continue
        if sorted([z for z in S if z[1]%2])!=sorted([z for z in R if z[1]%2]):continue
        if active(R)!=a:continue
        if e%3 and any(g&(g-1)==0 for g in gs):continue
        if (sum(8*(Q(1,8)-Q(1,b))**2 for b in gs if b%3)+
            sum(16*(Q(1,8)-Q(C[i],2*b))**2 for i,b in R if b%3)>h):
            continue
        m=sum(Q(C[i],a)**2 for i,a in R)+sum(Q(2,g*g) for g in gs)
        if 3*m-1+t<=h:yield R,gs

def costs(gs,k,u,L):
    # Each return value is sum k*(N(beta)-1)/g, at total extra charge u.
    if not gs:
        if u==0 and L==1:
            yield 0
        return
    g=gs[0]
    d=k//g
    for r in range(1,u//d+2):
        for a in costs(gs[1:],k,u-d*(r-1),L):
            yield a+d*(r*r-1)
    if len(gs)>1 and gs[1]==g and g%5==0 and L%g==0:
        for b in range(3,u//d+3):
            for v in range(1,b):
                if (b-v)%2 or 5*v*v>=b*b:
                    continue
                N=(b*b-5*v*v)//4
                for a in costs(gs[2:],k,u-d*(b-2),1 if g==L else L):
                    yield a+2*d*(N-1)


def run():
    Y=list(spectra())
    V=[(L,p,gs) for L,p,gs in Y if next(matches(p,gs),None)]
    print("Five, one supplementary pair. Spectra, joined",len(Y),len(V))
    S=set()
    W=0
    for L,p,gs in V:
        n,e,j,q,l,k,A=p
        u=A-q*C[n]-l
        if u<0 or (L>1 and u<k//L):
            continue
        W+=1
        assert (n,e,j,k//l)==(6,0,3,4) and u<l
        # No second nonrational static orbit here.
        assert L==1 or sum(gs.count(g)//2 for g in set(gs) if g%5==0)==1
        for a in costs(gs,k,u,L):
            S.add((k,2*(q*q-1)+a))
    print("  unit coefficient survivors and possible norm costs",W,sorted(S))
    assert all(0<a<k for k,a in S)


if __name__=="__main__":
    run()
