"""Two pairs of distinct quadratic codegrees. Exact elimination to the short tables.

A=(d,v,X,Y,m), G_{+-}=m(X+-Y sqrt(d))/2.
I=(a,j,y,h,E), chi(ν2)=(a+-j sqrt(d))/2, gamma=h sqrt(d).
The first stages use integers scaled by M=lcm(4mv,4nu).
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import gcd, isqrt, lcm, prod
from quartic_field import quadratic_rays
from quarticfour import (H2, cyclic, ds, factors, high, oddpart,
                         ordp, root, windows)
from quarticlarger import indices

EPS = F(1,10**7)
PREC = 10**9
DIRS = [(1,0),(0,1)] + [(l,1) for l in (1,2,3,4,5,6,8)] + [
    (l,-1) for l in (1,2,3,4)] + [(l,2) for l in (1,3,5,7)]


@cache
def bound(p):
    return EPS + min((C+F(4,7)+F(1,2)+(n+F(1,2))*F(3,5)) /
                     (l+1+F(8,5)*(n+F(1,2))) for l,n,C in windows(p)[1])


@cache
def mass(A):
    d,v,X,Y,m=A
    return F(X,m*v)


@cache
def diff(A):
    # Reciprocal difference divided by sqrt(d).
    d,v,X,Y,m=A
    return F(Y,m*v)


def gram(A):
    d,v,X,Y,m=A
    e=d%2
    h=m*X//d
    return (m*X-2*e*m*Y+e*h)//4,h,(m*Y-e*h)//2


def lengths(d):
    for v,X,Y,_ in quadratic_rays(d,2000,1):
        if not Y:continue
        for m in range(1,4000//X+1):
            T=m*X
            U=m*Y
            N=m*m*v
            if m*m*v*v<2*d*d*Y*Y or (4000-T)**2<d*U*U:continue
            if 4*T>3*N or T%d or T<2*d or N%d:continue
            e=d%2
            if (U-e*(T//d))%2 or (T-2*e*U+e*(T//d))%4:continue
            A=d,v,X,Y,m
            g,h,c=gram(A)
            b=c//h
            if min(g-2*l*c+l*l*h for l in (b,b+1))<=2:continue
            yield A


@cache
def ordered(d):
    return sorted(lengths(d),key=mass,reverse=True)


@cache
def determinant(p,d,e,v,u):
    return (not cyclic(p)%oddpart(d*e*v*u) and
            (not ordp(prod(ds(p))*d*e*v*u)%2 or not any(a%2 for a in ds(p))))


@cache
def partners(discriminant,A,B):
    d,v,X,Y,m=A
    e,u,U,V,n=B
    for q,k in factors(m).items():
        if d*X*Y%q==0 or q==2 and discriminant%2==0:continue
        if n%q==0 and d==e and (X*X*u-U*U*v)%q==0:continue
        if k%2!=int(discriminant%q==0):return False
    return True


@cache
def other_cost(p,d,e):
    return EPS+sum(root(F(1,c)) for c,t,u in p if c not in (d,e))


def initial(counts):
    for d in sorted({p[i][0] for p in high() for i in indices(p)}):
        profiles=[p for p in high() if d in (p[i][0] for i in indices(p))]
        for A in ordered(d):
            _,v,X,Y,m=A
            x=mass(A)
            if x<F(3,20):break
            counts['heavy']+=1
            for p in profiles:
                if 1-2*x>bound(p):continue
                for k in indices(p):
                    e=p[k][0]
                    for B in ordered(e):
                        z=mass(B)
                        if (z,B)>(x,A):continue
                        s=1-x-z
                        if s>bound(p):break
                        if s<F(1,4) or 2*(s*s+2*x*x+2*z*z)>1+s:continue
                        counts['lengths']+=1
                        u=B[1]
                        if not determinant(p,d,e,v,u):continue
                        counts['determinant']+=1
                        D=prod(ds(p))
                        if not partners(D,A,B) or not partners(D,B,A):continue
                        counts['partners']+=1
                        h=F(1,d)-2*d*diff(A)**2
                        k0=F(1,e)-2*e*diff(B)**2
                        if d==e:
                            h+=k0-F(1,e)
                            k0=F(0)
                        if h<0 or s>other_cost(p,d,e)+root(h)+root(k0):continue
                        counts['first']+=1
                        yield A,B,p


@cache
def norm_bound(ch,l,n):
    w=4*ch[0]*H2(ch,l,n)
    assert w.denominator==1
    return int(w)


@cache
def indicators(A):
    d,v,X,Y,m=A
    T=m*X
    M=4*m*v
    out=[]
    even=m*v%2==0
    split=d%8==1
    for a in range(-isqrt(8*T),isqrt(8*T)+1) if even else [2 if split else X*X//v-2]:
        w=a*Y//X
        r=1+isqrt(32*m*v//(d*X))
        for j in range(w-r,w+r+1) if even else [0 if split else X*Y//v]:
            g,h,c=gram(A)
            if d*j*j>8*T or (j-h)%2 or (a-(d%2)*j-2*g)%4:continue
            y=2*(a*X-d*Y*j)
            f=2*(a*Y-j*X)
            E=X*(a*a+d*j*j)-2*d*a*j*Y
            if E>8*M or 4*y*y+(M-2*y)**2>2*M*M:continue
            ch=(d,0 if split else 4,None)
            if all(8*d*d*(4*l*Y+n*f)**2<=norm_bound(ch,l,n)*M*M
                   for l,n in DIRS):
                out.append((a,j,y,f,E))
    return M,out


@cache
def gap(A):
    g,h,c=gram(A)
    tails=[h]+[g-1+2*l*c+l*l*h for l in range(-25,26)]
    if 3 in tails:return 10
    if 5 in tails:return 8
    return 7


@cache
def two(p,d,e):
    a=next(c for c in p if c[0]==d)
    b=next(c for c in p if c[0]==e)
    return [(l,n,norm_bound(a,l,n),norm_bound(b,l,n),PREC//10**7+
             sum(int(PREC*root(H2(c,l,n)))+1 for c in p if c[0] not in (d,e)))
            for l,n in DIRS]


@cache
def three(p,g):
    return [(int(20*l),int(20*n),int(PREC*20*(C+F(4,g)+EPS))+1)
            for l,n,C in windows(p)[1]]


def evaluate(A,B,p,counts):
    d,v,X,Y,m=A
    e,u,U,V,n=B
    a0,L0=indicators(A)
    b0,L1=indicators(B)
    M=lcm(a0,b0)
    aa=M//a0
    bb=M//b0
    M2=M*M
    x,w,z,t=4*X*aa,4*Y*aa,4*U*bb,4*V*bb
    s=M-x-z
    L=s*s+2*x*x+2*z*z
    dyad=all(oddpart0(q.denominator)==1 for q in (mass(A),mass(B)))
    D2=two(p,d,e)
    D3=three(p,max(gap(A),gap(B)))
    for a,j,y0,h0,E0 in L0:
        y,h,E=y0*aa,h0*aa,E0*aa
        for c,k,b0,f0,P0 in L1:
            if A==B and (a,j)<(c,k):continue
            b,f,P=b0*bb,f0*bb,P0*bb
            Q=M-y-b
            counts['evaluations']+=1
            if Q<abs(M-2*s) or Q*M<3*L-M*(M+s):continue
            if (Q-4*s+3*M)*(M2-L)<2*M*(M-s)**2:continue
            if Q*Q+2*y*y+2*b*b>M2 or Q*Q>(8*M-E-P)*s:continue
            if Q==2*s-M and not dyad:continue
            counts['moments']+=1
            # R stores the lower bound times 2 M^2.
            R=max(2*M*(5*s-2*Q-2*M),M*(2*s+Q-M),8*L-2*M*(M+s+Q),
                  24*L-2*M*(3*M+5*s+3*Q),2*M*s if v*m*u*n%3 else -2*M2)
            if any(PREC*(M*(l*s+r*Q)+10*R)>cost*M2 for l,r,cost in D3):continue
            counts['third']+=1
            for l,r,H,G,C in D2:
                u0=H*M2-8*d*d*(l*w+r*h)**2
                v0=G*M2-8*e*e*(l*t+r*f)**2
                if d==e:
                    u0+=v0-G*M2
                    v0=0
                if min(u0,v0)<0:break
                cost=C+isqrt(u0*PREC**2//(4*d*M2))+isqrt(v0*PREC**2//(4*e*M2))+2
                if abs(l*s+r*Q)*PREC>M*cost:break
            else:
                counts['second']+=1
                J=a,j,F(y,M),F(h,M),F(E,M)
                K=c,k,F(b,M),F(f,M),F(P,M)
                yield A,J,B,K,p


def oddpart0(n):
    return n//(n&-n)


@cache
def entries(A,y,B,b):
    # S and V entries on the two normalized pair sums.
    x=mass(A)
    z=mass(B)
    h=gcd(A[-1],B[-1])
    same=A[0]==B[0]
    out=[]
    def norm(r,x,z):
        return max((1-2*x-r)**2+r*r+2*x*x,(1-2*z-r)**2+r*r+2*z*z)<=1
    for i in range(-h,h+1):
        if not same and i%2:continue
        r=F(i,h)
        if not norm(r,x,z):continue
        for j in (range(-h,h+1) if h%2==0 else [i]):
            if not same and j%2:continue
            t=F(j,h)
            if not norm(t,y,b):continue
            w=2*r-t
            a1=4*x-2*y+w
            b1=4*z-2*b+w
            if min(a1,b1)>=0 and a1*b1>=w*w:out.append(r)
    return set(out)


def C(m):return (5,5,5,1,m)
def L(m):return (5,5,10,4,m)
def T(m):return (5,5,25,11,m)
def M(m):return (5,1,3,1,m)
def H(m):return (8,2,4,1,m)
def N(m):return (8,2,20,7,m)


def small_three(row,r):
    A,J,B,K,p=row
    if A!=C(3):return True
    k=2 if prod(ds(p))%3 else 1
    if F(1-k,3) not in r:return False
    z=mass(B)
    R=1-z if k==1 else F(3,2)-z-K[2]/2
    if R>1:return False
    s=1-mass(A)-z
    Q=1-J[2]-K[2]
    return all(l*s+t*Q+R<=cost+F(2,5)+EPS for l,t,cost in windows(p)[1])


def separate_five(A,J):
    d,v,X,Y,m=A
    if v!=5:return False
    a=5**ordp(m,5)
    g,h,c=gram(A)
    return h%(a*a)==0 and h//(a*a)>=2 and c%a==0 and J[1]%a==0


def parity_five(row):
    A,J,B,K,p=row
    if A[1]!=B[1] or cyclic(p)!=5:return True
    if A[-1]%5 and not B[-1]%5:return separate_five(B,K)
    if B[-1]%5 and not A[-1]%5:return separate_five(A,J)
    return True


def active(A):
    return A[-1]%2==0 and A[2]%2==1


def sign(A,B):
    return 1 if (A[2]*A[3]-B[2]*B[3])%4==0 else -1


def fixed_at_two(row):
    A,J,B,K,p=row
    if not active(A):A,J,B,K=B,K,A,J
    if not active(A) or (J[2]==mass(A) and K[2]==mass(B)):return True
    al=sign(A,B) if active(B) else 0
    beta=5*(diff(A)+J[3]+al*(diff(B)+K[3]))
    if abs(beta)>(F(3,4) if al else F(1,2)):return False
    s=1-mass(A)-mass(B)
    Q=1-J[2]-K[2]
    t=1-50*(diff(A)**2+diff(B)**2)
    assert t>=0 and p[0][0]==5
    for l,n in DIRS:
        bound0=(abs(l-n)*root(t)+abs(n*beta))*root(F(1,5))
        if l*s+n*Q>bound0+sum(root(H2(c,l,n)) for c in p[1:])+EPS:return False
    return True


def obstruct(row):
    A,J,B,K,p=row
    if not parity_five(row) or not fixed_at_two(row):return False
    if prod(ds(p))%2 and A[2]*B[2]%2 and (ordp(A[-1])+ordp(B[-1]))%2:
        return False
    return True


def dyadic(row):
    A,J,B,K,p=row
    if not active(A):A,J,B,K=B,K,A,J
    if not active(A) or B[-1]%2:return True
    if not active(B):
        return mass(B).denominator%2==1 and mass(B)==K[2]
    if prod(ds(p))%2 and cyclic(p)!=5:return True
    if (A[-1]%4==2)!=(B[-1]%4==2):return False
    g,h,c=gram(A)
    u,v,w=gram(B)
    a,j=(J[0]-J[1])//2,J[1]
    b,k=(K[0]-K[1])//2,K[1]
    if sign(A,B)<0:u,b,k=u+v+2*w,b+k,-k
    return (g+u-2*(a-b))%8==0 and (h+v-2*(j-k))%8==0


def other_rows(row):
    A,J,B,K,p=row
    if B==C(4):A,J,B,K=B,K,A,J
    if A==C(4) and (mass(B).denominator%2==0 or mass(B)!=K[2]):return None
    return A,J[:2],B,K[:2],ds(p)[1]


def run():
    counts=Counter()
    assert max(bound(p) for p in high())<F(69975,100000)
    D=[]
    for A,B,p in initial(counts):
        for row in evaluate(A,B,p,counts):
            _,J,_,K,_=row
            r=entries(A,J[2],B,K[2])
            if r:D.append((row,r))
    counts['sums']=len(D)
    assert counts == dict(heavy=90,lengths=47487,determinant=35593,partners=9104,
                       first=3022,evaluations=727267,moments=388622,third=13081,second=2467,sums=1588)
    print(counts,flush=True)
    assert Counter((r[0][0],r[2][0]) for r,_ in D)=={(5,5):1558,(5,8):17,(8,5):11,(8,8):2}
    Z=[r for r,_ in D if (r[0][0],r[2][0])!=(5,5)]
    assert len(Z)==30 and {ds(r[-1]) for r in Z}=={(5,8,40),(8,16,16)}
    Y=[z for r in Z if (z:=other_rows(r)) is not None]
    h=(8,2)
    expected={(C(4),j,H(10),(4,1),8) for j in ((4,0),(6,2))}
    expected.add((C(4),(6,2),N(50),(72,25),8))
    expected.update((H(8),h,L(8),k,8) for k in [(8,4),(14,6),(20,8)])
    expected.update((H(8),h,L(10),k,8) for k in [(14,6),(22,10)])
    expected.update([(H(8),h,L(9),(18,8),8),(H(8),h,C(5),(3,1),8),
                     (H(8),h,H(10),(4,1),8),(H(8),h,H(8),h,16)])
    assert len(Y)==12 and set(Y)==expected
    print('Cases with discriminant eight after applying the condition at two',len(Y))
    D=[(r,t) for r,t in D if r[0][0]==r[2][0]==5]
    doubles=[r for r,t in D if r[0]==r[2]==C(4)]
    assert len(doubles)==30
    for A,J,B,K,p in doubles:
        if prod(ds(p))%2 and cyclic(p)==1:
            assert ds(p)[1]>=13 and ds(p)[2]>=65 and J[2]==K[2]==F(1,2)
    D=[(r,t) for r,t in D if r[0]!=C(4) or r[2]!=C(4)]
    D=[r for r,t in D if small_three(r,t)]
    assert len(D)==308
    D=[r for r in D if obstruct(r)]
    assert len(D)==33
    D=[r for r in D if dyadic(r)]
    a,b,c,d,e=(3,1),(6,2),(14,6),(18,8),(7,3)
    expected={(C(3),a,C(3),a,i) for i in (8,20)}
    expected.update((C(3),a,C(4),b,i) for i in (12,15))
    expected.update([(C(3),a,L(8),c,15),(C(5),a,M(15),e,15),(M(15),e,M(15),e,15),
                     (L(10),(20,8),C(5),a,15),(L(10),(22,10),M(15),e,15),
                     (C(4),b,L(9),d,8),(C(4),b,C(5),a,8),(L(9),d,C(5),a,8)])
    expected.update((C(4),b,L(10),k,8) for k in (b,c))
    expected.update((C(4),b,T(36),k,8) for k in (c,(42,18)))
    assert len(D)==16 and {(A,J[:2],B,K[:2],ds(p)[1]) for A,J,B,K,p in D}==expected
    assert {ds(r[-1]) for r in D}=={(5,8,40),(5,12,60),(5,15,15),(5,20,20)}
    print('Cases of discriminants five and five after applying local tests',len(D))
    bounds()


def bounds():
    """Outward rational checks of the final third-rotation estimates."""
    def h(a):return root(F(1,a))
    def check(total,cost,lower):
        assert total-cost-EPS>F(lower,1000)
    H=2*h(8)+4*h(40)
    # Tables with a discriminant eight.
    check(2,root(F(10))/2,418)
    check(F('2.425'),F(7,4)*h(5)+root(4-2*F(4,5)**2)*h(8)+4*h(40),426)
    for R in (F(19,36),F(5,12)):
        p=F(7,4)**2-(R==F(5,12))*F(8,9)
        check(3*F(19,36)+F(3,4)*F(5,18)+R,root(p)*h(5)+F(1,2)+4*h(40),404)
    # Discriminant five twice.
    for D in ((5,8,40),(5,20,20)):
        p=next(p for p in high() if ds(p)==D)
        _,_,G=next(row for row in windows(p)[1] if row[:2]==(F(9,5),F(9,10)))
        check(F(19,10),G,239)
    for n,C0 in ((F(1),2*h(12)+2*h(60)),(F(43,100),3*h(15))):
        check((1+n)*F(5,12)+n/6+F(3,4),(F(1,3)+n/4)*h(5)+C0,445)
    check(F('2.425'),F(3,2)*h(5)+H,414)
    assert root(1-2*(F(1,4)**2+F(11,36)**2))<F('.830')
    check(3*F(11,18)+F(1,3)+F(1,2),(F('.830')+F(3,4)+F(4,9))*h(5)+H,421)
    check(3*F(11,18)+F(1,3)+F(17,36),(F('.830')+F(3,4)+F(15,36))*h(5)+H,406)
    assert root(1-2*(F(1,4)**2+F(4,9)**2))<F('.693')
    t=1-2*(F(1,5)**2+F(4,9)**2)
    assert root(t)<F('.725') and 3*t/2<F('.788')
    for alpha,a3 in ((F(2,9),F(4,9)),(F(1,3),F(1,9))):
        check(3*F(19,36)+F(5,18)+F(3,4)-alpha,(F('.693')+F(1,4)+a3)*h(5)+H,428)
        check(4*F(26,45)+F(4,5)-alpha,(F('.725')+F('.788')+a3)*h(5)+H,673)


if __name__=='__main__':
    run()
