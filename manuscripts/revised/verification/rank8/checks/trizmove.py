"""Two commuting fixed simples. The shared irrational pair."""
from math import isqrt, gcd, lcm
from fractions import Fraction as Q
from functools import cache
from collections import Counter
from itertools import product
from triplane import dot
from trizstatic import fieldrange, fundamentalpair, factors
from trizero import missed
from twoextra import seq, square, modes
from twoforms import v2, ord2
from tritwo import upper
from tworanges import root
from trimove import rho


def indices():
    for c in fieldrange(72):
        if any(p%4==3 for p,_ in factors(c)):continue
        j,R=max(modes(c))
        for i in range(1,15):
            t,B,C=seq(c)[i]
            a=1/rho(t)+1/rho(seq(c)[i+1][0])
            U=root(2*R*R/(c*rho(t)))+4*root(Q(1,t-2))
            low=min(j*Q(3,8)+Q(3,4),j*Q(7,16)+1-root(Q(1,2)))
            if c*9>64*a or low>U:break
            for N in set(fundamentalpair(c)):
                n=next(j for j in range(i+1,i+7)
                       if seq(c)[j][1]==N and (not seq(c)[1][0]%2 or j%3==0))
                v=1/rho(t)+1/rho(seq(c)[n][0])
                a0=Q(3,8) if square(2*B*N*8) else Q(7,16)
                if c*a0*a0>v:continue
                yield c,i,N,n
        else:raise AssertionError


@cache
def rotations(c,i,k):
    t,B,C=seq(c)[i]
    L=isqrt(B*(t-2)//c)
    u=Q(C,k)
    out=[]
    r=isqrt(4*C*k*B//c)
    for y in range(-r,r+1):
        w=Q(c*y*y,k*k*B)
        assert c*L%B==0
        g=c*L*y//B
        a=isqrt(4*k*k*(4*u-w)//1)
        for x in range((g-a)//C,(g+a)//C+1):
            if (x*x-c*y*y)%4:continue
            if k*k*B%2==0 and (x%2 or (x*x-c*y*y)%8):continue
            R=Q(C*x-g,2*k)
            if c in (5,13) and i%3 and R!=u:continue
            if k*k*B%2 and R!=u:continue
            A=(R*R+w)/u
            if A+R*R/(Q(1,2)-u)>4:continue
            shift=x*u-2*R
            op=tuple(((j*u+R)**2*(t-2)-4*(j*u+R)*shift+4*w)/(t+2)
                     for j,E in modes(c))
            if any(c*z>E*E for z,(j,E) in zip(op,modes(c))):continue
            out.append((x,y,R,A,op))
    return out


def tail():
    for c,i,N,n in indices():
        T=seq(c)[n][0]
        t,B,C=seq(c)[i]
        for k in range(2*C+1,5*C):
            if k*k*B%c or k*B*C%c:continue
            u=Q(C,k)
            z=Q(1,2)-u
            s=z-Q(1,30000)
            if z>=Q(27,100) or c*(s*s*rho(T)+u*u*rho(t))>1:continue
            p=2/(s*30000**2)
            H=upper(c,s,p)
            for a,b,r,A,op in rotations(c,i,k):
                q=1-r
                if q-root(Q(8,30000))<=H:
                    yield c,i,N,k,a,b,r,A


def range_k(c,i,N):
    t,B,C=seq(c)[i]
    # The last entry is a divisor of k0 since k0*N is a multiple of k*B.
    for k in range(2*C+1,100*C):
        if k*k*B%c or k*B*C%c:continue
        yield k,Q(C,k),k*B//gcd(B,N)


@cache
def rational(c,i,N):
    B=seq(c)[i][1]
    return tuple(l for l in range(8,30000,2) if square(2*B*N*l)
                 and (l%4==0 or l%12==6 and l<312))


def window(cnt):
    for c,i,N,n in indices():
        t,B,C=seq(c)[i]
        T=seq(c)[n][0]
        P=rho(T); R=rho(t)
        for k,u,K in range_k(c,i,N):
            z=Q(1,2)-u
            for l in rational(c,i,N):
                if l>=100 and u<=Q(1,10):continue
                s=z-Q(1,l)
                if s<=0:continue
                L=lcm(4,K,l)
                if v2(L*s)>1:continue
                if not l%4 and 2*(1-v2(s))+ord2(N)<5:continue
                if c*(P*s*s+R*u*u)>1:continue
                cnt['masses']+=1
                L1=s*s+2*u*u*t/(t+2)+Q(2,l*l)+Q(3,16)+Q(l%4!=0,144)+2*z*z/3
                if L1>=Q(5,6):continue
                lo=max(3*L1-Q(5,6)-s,2*s-Q(1,3),Q(5,21)-2*s,
                       -Q(5,3)+4*s+2*(Q(2,3)-s)**2/(Q(5,6)-L1))
                p=min(s/T,2/(s*L*L*N))
                hi=upper(c,s,p)
                if lo>hi:continue
                x0=min(root(Q(1,2)),Q(max(missed(l,2)),l))
                if 1-x0-root(8*u*z)>hi:continue
                cnt['window']+=1
                yield c,i,N,k,l,u,s,z,lo,hi,p


def records(cnt):
    for c,i,N,k,l,u,s,z,lo,hi,p in window(cnt):
        for a,b,r,A,op in rotations(c,i,k):
            for E in ((2,4) if not l%4 else (2,)):
                if A+r*r/z>E:continue
                for x in missed(l,E):
                    q=1-Q(x,l)-r
                    if not lo<=q<=hi:continue
                    if q*q+Q(2*x*x,l*l)+r*r*Q(5,3)>1:continue
                    if any(c*(m+max(0,abs(j*s+q)-2*abs(j)*p-2*root(8*p))**2)>D*D
                           for (j,D),m in zip(modes(c),op)):continue
                    for m in ((2,0) if E==2 and not l%4 else (0,)):
                        R=10-E-m-(2 if l%4 and x<1 else 0)
                        W=s*(R-Q(x*x,l)-A)-q*q
                        if square(c*N*W):
                            yield c,i,N,k,l,a,b,x,R,W


def signed_planes(cnt):
    from trimove import planes
    unique=set()
    for c,i,N,k,l,a,b,x,R,W in records(cnt):
        cnt['angles']+=1
        for p,q,L,H,v,M in planes(c,i,k,l,True):
            cnt['planes']+=1
            for e in product([1],[1],(1,-1) if R==8 else [0],(1,-1),(1,-1)):
                if (dot(e,p),dot(e,q),dot(e,L))!=(a,b,x):continue
                s=Q(1,2)-Q(1,l)-Q(seq(c)[i][2],k)
                if W*M!=s*dot(e,v)**2:continue
                cnt['signs']+=1
                unique.add(((c,i,N,k,l),p,q,L,H,v,M,e))
    return sorted(unique)


def bounded_plane(key,p,q,L,H,v,M,e,cnt):
    from trimove import cap
    c,i,N,k,l=key
    s=Q(1,2)-Q(1,l)-Q(seq(c)[i][2],k)
    top=cap(s,H,v,M)
    T=seq(c)[1][0]
    t0,t=2,T
    n=0
    while (t-2)*s*M<=top*top:
        n+=1
        cnt['index']=max(cnt['index'],n)
        t0,t=t,t*T-t0
        if n<=i or (T%2 and n%3):continue
        if not square(Q(t0+2,N)):continue
        K=isqrt((t0+2)//N)/s
        if K%l or K%4 or K%k or (K*N)%(k*seq(c)[i][1]):continue
        m2=(t0-2)*s*M
        if not square(m2) or m2%1:continue
        m=isqrt(int(m2))
        tr=tuple(2*A+B*m/(s*M) for A,B in zip(H,v))
        nm=tuple(A*A+(A*B*m-B*B)/(s*M) for A,B in zip(H,v))
        if not all(X>=0 and X%1==0 and Y%1==0 and Y and K*K*N%Y==0
                   and square((X*X-4*Y)/c) for X,Y in zip(tr,nm)):continue
        order=(1,2,3,4) if tr[3]<tr[4] else (1,2,4,3)
        rows=tuple(tuple(int(y[j]) for j in order) for y in (tr,nm,p,q,L,e))
        yield (c,i,k,l,n,int(K)),rows


def split_plane(key,p,q,L,H,v,M,e):
    c,i,N,k,l=key
    assert (i,l)==(1,8) and (c,N,k) in ((5,5,3),(8,2,6))
    order=(1,2,3,4) if H[3]==2 else (1,2,4,3)
    h=1 if c==5 else 2
    a=q[2]
    assert abs(a)==1
    rows=tuple(tuple(y[j] for j in order) for y in (H,v,L,p,q))
    assert rows==((3,0,2,0),(0,1,0,2),(-1,0,2,0),
                  (0,h*a,-2,-h*a),(0,a,0,-a))
    assert M==6
    assert e[order[2]]==1 and e[2] in (a,0)
    assert e[order[3]]==(a if e[2] else -a)
    return c,a,e[2],e[order[3]]


def run():
    I=list(indices())
    print("Indices (c, i, squareclass, first n)",I)
    assert len(I)==19 and not list(tail())
    C=Counter()
    data=signed_planes(C)
    split=set()
    finite=set()
    for A in data:
        if not any(x*y for x,y in zip(A[4],A[5])):
            split.add(split_plane(*A))
            C['disjoint']+=1
        else:
            finite.update(bounded_plane(*A,C))
    assert len(data)==48 and C['disjoint']==16
    assert len(split)==8 and len(finite)==2
    print("Two commuting fixed points, moving shared pair",sorted(C.items()))
    for z in sorted(finite):print("Finite table",z)
    print("Disjoint supports (c, sign, Q mean, Y sign)",sorted(split))


if __name__=='__main__':
    run()
