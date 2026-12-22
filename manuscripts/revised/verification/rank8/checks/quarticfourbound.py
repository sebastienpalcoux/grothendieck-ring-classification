"""The bounded quadratic pair beside a four. Exact integer and rational tests."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product, combinations_with_replacement
from math import gcd, lcm, isqrt, prod

from quarticfour import (high, ds, split, cyclic, factors, ordp, oddpart,
                         indicators, bound, H2, root, windows, TWO, prices)
from quarticlarger import ab, indices, DIRS
from quarticbigpole import short, iw, pre

B=10**8
K40=(5,8,40)
K15=(5,15,15)
K16=(8,16,16)
K24=(8,12,24)
K60=(5,12,60)
K136=(8,17,136)


@cache
def companions(k,d,v,dyad,full):
    return tuple(h for h in range(8,10000) if h!=20 and h%4!=2
                 and k%oddpart(h*d*v)==0 and (full or (ordp(h*d*v)+dyad)%2==0))


def partner(ph,M):
    d,v,X,Y,m=M
    a=prod(ds(ph))
    denied=1
    for l,e in factors(m).items():
        if (d*X*Y)%l:
            if l==2 or e%2!=int(a%l==0):return 0
            denied*=l
    return denied


def poles(M,a,j):
    d,v,X,Y,m=M
    return F(X,m*v),F(X*a-d*Y*j,2*m*v)


def initial():
    for d in sorted({ph[i][0] for ph in high() for i in indices(ph)}):
        for v,X,Y,m in short(d):
            M=(d,v,X,Y,m)
            z=F(X,m*v)
            base=F(3,4)-z
            for ph,i in pre(d):
                k=ds(ph)
                denied=partner(ph,M)
                if not denied:continue
                top=min(bound(ph,2),ab(ph,i,1,0)[0]+root(F(1,d)-2*d*F(Y,m*v)**2))
                if base-F(1,8)>top:continue
                H=[]
                for h in companions(cyclic(ph),d,v,ordp(prod(k)),all(t%2==0 for t in k)):
                    s=base-F(1,h)
                    if s>top or (m*X>=4000 and h>=2000):break
                    if s<F(1,4) or gcd(h,denied)>1:continue
                    if k==K40 and h==d==8 or k==K15 and h==9:continue
                    if d==5 and v==1 and m%25 and h%5:continue
                    H.append(h)
                if H:yield M,ph,i,H


def floor(x):
    return x.numerator//x.denominator


@cache
def directions(ph,i):
    return tuple((l,-floor(-C*B),H.numerator,H.denominator)
                 for l,n in TWO if n for C,H,e in [ab(ph,i,l,n)])


@cache
def intervals(ph,z,h):
    s=F(3,4)-z-F(1,h)
    L=s*s+F(1,4)+F(4,h*h)+2*z*z
    if 2*L>1+s:return None
    lo=max(1-2*s,2*s-F(1,2),3*L-1-s,4*s-3+2*(1-s)**2/(1-L))
    hi=min([F(1)]+[(g+F(9,10)-(l+1)*s)/(n+F(1,2)) for l,n,g in windows(ph)[1]])
    if lo>hi:return None
    return s,L,floor(lo*B),-floor(-hi*B),floor(s*B)


@cache
def evaluations(M):
    d,v,X,Y,m=M
    return tuple((a,j,b,E,floor((1-b)*B),-floor((b-1)*B),a*Y-j*X)
                 for a,j,b,y,E in iw(*M) if E<=8)


def scalar(M,ph,i,H):
    d,v,X,Y,m=M
    z=F(X,m*v)
    tables=[(h,I) for h in H for I in [intervals(ph,z,h)] if I]
    if not tables:return
    # First bound Q by projecting the difference of the two labels.
    # All endpoints rounded outwards. 2*m*v is the denominator of the
    # difference after dividing by sqrt(d).
    P=directions(ph,i)
    assert len(P)==len(TWO)-1
    A=(2*m*v)**2
    W=[(h,I,indicators(h,1))for h,I in tables]
    U=(not split(ph) or all((m%8==0 or h%8==0) and I[0]>bound(ph,1)
                            for h,I in tables))
    for a,j,b,E,left,right,dy in evaluations(M):
        if d%2 and ordp(m)==1 and z!=b:continue
        if d%8==5 and z.denominator%2==0 and U:
            if m*X%(4*d) or (2*j-m*X//d)%8:continue
        T=[]
        for l,C,p,q in P:
            r=p*A-2*d*q*(2*l*Y+dy)**2
            if r<0:break
            T.append((l,C+isqrt(r*B*B//(q*A))+1))
        else:
            a8=(8-E).numerator*B*B
            b8=(8-E).denominator
            pole=(m%3==0 and m%9!=0 and (z.denominator*b.denominator)%3==0)
            for h,(s,L,lo,hi,s0),C in W:
                hi=min(hi,min(g-l*s0 for l,g in T))
                if lo>hi or max(0,lo-right,left-hi)**2*h*b8>a8:continue
                if pole and h%3 and 2*m%h:continue
                for c in C:
                    if c*B<(left-hi)*h or c*B>(right-lo)*h:continue
                    if pole and h%3 and not 0<=c<=2:continue
                    if not split(ph):
                        if ordp(h)==2 and c%4:continue
                        if h==36 and c>=8 or h==100 and c>=24:continue
                        if not h&(h-1) and (2*c-h-4)%8:continue
                    w=F(c,h)
                    Q=1-w-b
                    if Q*Q+4*w*w+2*b*b>1 or Q*Q/s+w*c+E>8:continue
                    R=max(5*s-2*Q-1,s+(Q-1)/2,4*L-s-Q-1,12*L-5*s-3*Q-3)
                    if m%3 and h%3:R=max(R,s)
                    if prices(ph,s,Q,R):yield (M,ph,i,h,c,a,j)


def first():
    return [r for x in initial() for r in scalar(*x)]

AB=[(u,v,w) for u in range(3) for w in (0,-1) for v in [-u-2*w]
    if u*u+v*v+2*w*w<=4+2*u]
DE=[(u,v,w) for u in range(-2,5,2) for w in (-2,0,2) for v in [4-u-2*w]
    if u*u+v*v+2*w*w<=16]
I=(1,1,2)
PAIRS=tuple(combinations_with_replacement(range(3),2))


def pos(T):
    a,b,c,d,e,f=T
    return (min(a,d,f)>=0 and a*d>=b*b and a*f>=c*c and d*f>=e*e
            and a*d*f+2*b*c*e>=a*e*e+d*c*c+f*b*b)


def columns(h,c,z,u,v,w,x):
    # Each row lists entries at one P, A, H and one C, in that order.
    # The three arguments for the columns are A, H and the sum w.
    return ((F(1,4) if c is None else F(0),F(u,4),F(v,4),F(w,4)),
            (F(1 if c is None else c,h),F(v,4),1-F(v,4)-F(4*(1 if c is None else c)+2*x,h),F(x,h)),
            (z,F(w,2),F(2*x,h),1-2*z-F(w,4)-F(x,h)))


def projection(S,N,cap,beta):
    # Inner products of Z with each column if V fixes the four.
    M4=tuple(tuple(4*q-r for q,r in zip(X,Y)) for X,Y in zip(S,N))
    for M,l,n in ((S,1,0),(N,0,1),(M4,4,-1)):
        Z=[]
        for i,L in enumerate(M):
            q=beta[i]*I[i]
            p=n*q+l*(2*(i==0)+F(q,2))
            Z.append(p-4*L[0]-sum(I[j]*b*L[j+1] for j,b in enumerate(beta)))
        if cap==0 and any(Z):return False
        if cap is None:Z=[0]*3
        T=[]
        for i,j in PAIRS:
            y=sum(k*a*b for k,a,b in zip((4,1,1,2),M[i],M[j]))+F(Z[i]*Z[j],cap or 1)
            a=(i==j)*I[i]
            if l==1:T.append(a+M[j][i+1]*I[i]-2*y)
            elif l==0:T.append(a-y)
            else:T.append(5*a+4*N[j][i+1]*I[i]-y)
        if not pos(T):return False
    for l in (-2,2):
        if not pos([(i==j)*I[i]+I[i]*(N[j][i+1]+l*S[j][i+1])for i,j in PAIRS]):return False
    return True


def gram(ph,h,m,X,S,N):
    f=lcm(4,h,m)
    idx=4 if ds(ph) in (K24,K16) else 2 if any(e%2==0 for e in ds(ph)) else 1
    # Tr D is a multiple of f*idx. Intersect progressions by CRT.
    a,b=0,f*idx
    for L,P in combinations_with_replacement(S+N,2):
        u=L[0]*P[0]
        v=sum(k*x*y for k,x,y in zip((4,h,m*X),L[1:],P[1:]))
        q=lcm(u.denominator,v.denominator)
        l,r=int(u*q)*b,-int(q*v)-int(q*u)*a
        g=gcd(l,q)
        if r%g:return False
        q//=g
        a+=b*(r//g*pow(l//g,-1,q)%q)
        b*=q
    return True


def meet(ph,h,M,z):
    if h%2:return False
    if split(ph):return False
    return not h&(h-1) or M[1]*M[-1]%2 or (F(1,h)+z).denominator%2==0


def matrices(row):
    M,ph,i,h,c,a,j=row
    d,v,X,Y,m=M
    z,b=poles(M,a,j)
    s=F(3,4)-F(1,h)-z
    Q=1-F(c,h)-b
    initial_same=meet(ph,h,M,z)
    if b==F(1,2) and 2*m%h and Q<2*s-F(1,3):return
    pole3=m%3==0 and m%9 and h%3 and (z.denominator*b.denominator)%3==0
    f=h//gcd(h,m)
    allowed={t for t in (F(1,2),F(1),F(3,2),F(2)) if
             Q>=2*s-1+1/t and not(t==2 and b==F(1,2) and 2*m%h) and
             prices(ph,s,Q,5*s-2*Q-2+2/t)}
    if not allowed:return
    for u,l,r in AB:
        same=initial_same or (ds(ph)==K136 and h==d==8 and z==F(1,4) and u==0)
        if same and (2*c-h-4)%8:continue
        if not u and d%8==5 and z.denominator%2==0:
            if m*X%(4*d) or (2*j-m*X//d)%8:continue
        if u%2 and (h%8==0 or m%8==0 or v%2==0 and m%4==0):continue
        if h*l%4 or m*r%4:continue
        if (u,l,r)==(1,1,-1) and ordp(h)==2:continue
        if same and (h*l//4-u)%2:continue
        for U,L,R in DE:
            if h*L%4 or m*R%4:continue
            if h%2 and l!=L or m*v%2 and r!=R:continue
            t=1+F(U-2*u,4)
            if t not in allowed:continue
            if same:
                if h%8==0 and t==F(3,2):continue
                if (4*u+h*h*l//4-2*(U-h*L//4))%8:continue
            cap=4+2*u-u*u-l*l-2*r*r if U==4 else None
            for x in range(-h,h+1,f):
                if same and (x-r)%2 or pole3 and x!=2:continue
                S=columns(h,None,z,u,l,r,x)
                for y in ([x] if h%2 or m*v%2 else range(-h,h+1,f)):
                    if h%2==0 and (y%2 or h*L%8):continue
                    if same and (4*r+h*x-2*(R-y))%8 or pole3 and y!=2*c:continue
                    N=columns(h,c,b,U,L,R,y)
                    if not gram(ph,h,m,X,S,N):continue
                    if not projection(S,N,cap,(u,l,r)):continue
                    yield (u,l,r,x,U,L,R,y)


def eight(row,L):
    M,ph,i,h,c,a,j=row
    d,v,X,Y,m=M
    z,b=poles(M,a,j)
    u,l,r,x,U,L,R,y=L
    if not meet(ph,h,M,z) and not (ds(ph)==K136 and h==d==8 and z==F(1,4) and u==0):return True
    if (u,l,r,x,U,L,R,y)==(2,0,-1,1,4,0,0,2) and z==F(1,4):return False
    if U-2*u!=4:return True
    if x or y:return False
    k=ds(ph)
    if k==K16 and v%2:return False
    if k==K24:
        if not ordp(d*v)%2:return False
        if d in (8,24) and v%2 and (m%32 or a%8!=4 or j%4):return False
    if k==K136 and d==8 and v==1 and ordp(m)==3:return False
    if d==12 and v==6:
        if ordp(m)!=2 or m==4 and X==6:return False
        if m==20 and X==18 and (k==K24 or k==K60 and (a,j)==(36,10)):return False
    return True


def single_nine(row):
    M,ph,i,h,c,a,j=row
    d,v,X,Y,m=M
    if h!=9 or not m%3:return True
    z,b=poles(M,a,j)
    s=F(23,36)-z
    q=F(8,9)-b
    if prod(ds(ph))%3==0:
        assert cyclic(ph)==1 and (v%3 or (d%3==0 and v%9))
        return 2*s+q<=F(1,10**7)+sum(root(H2(a,2,1))*(F(1,2) if a[0]%3 else 1)
                                      for a in ph)
    # Local eigenvalues in ninths, on the three nontrivial modes.
    for n in product(range(-7,9,3),repeat=3):
        r=8-sum(n)
        if r*r+sum(x*x for x in n)>80:continue
        if cyclic(ph)>1:
            if n[0]!=n[2]:continue
            E=(8-4*n[0],r-n[1],r-n[1])
        else:
            E=tuple(2*(r+x)-8 for x in n)
        if min(E)<-3 or max(E)>9:continue
        g=[F(t+3,12)for t in E]
        for l,k in DIRS:
            t=F(2*l*Y+k*(a*Y-j*X),2*m*v)
            G=g[i]*H2(ph[i],l,k)-2*d*t*t
            if G<0:break
            u=root(g[i]*G)+F(1,10**7)
            for e,(f,w) in enumerate(zip(g,ph)):
                u+=((1-f)/3+(f if e!=i else 0))*root(H2(w,l,k))
            if l*s+k*q>u:break
        else:return True
    return False


def finals():
    Z=first()
    M=[(r,L) for r in Z for L in matrices(r)]
    E=[(r,L) for r,L in M if r[3]!=8 or eight(r,L)]
    W=[(r,L) for r,L in E if single_nine(r)]
    print('Four, bounded quadratic pair',len(Z),len(M),len(E),len(W))
    assert (len(Z),len(M),len(E),len(W))==(16373,181,90,35)
    return W


def run():
    W=finals()
    O={}
    for (M,ph,i,h,c,a,j),(u,l,r,x,U,L,R,y) in W:
        assert (u,l,r,U,L,R)==(0,0,0,4,0,0)
        O.setdefault((ds(ph),h,c,M),[]).append((a,j,x,y))
    assert len(O)==17
    for (fields,h,c,M) in sorted(O):
        print('Bounded',fields,h,c,M,sorted(O[fields,h,c,M]))


if __name__=='__main__':
    run()
