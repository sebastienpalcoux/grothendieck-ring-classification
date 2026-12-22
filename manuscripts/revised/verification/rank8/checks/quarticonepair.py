"""One quadratic pair and two rational characters at rational lengths."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod, isqrt, gcd
from collections import Counter, defaultdict
from quarticfour import (high, indicators, ds, cyclic, factors, oddpart, ordp,
                         split, prices, CUT, H2, root, TWO, EPS)
from quarticrat import upper, FIFTEEN
from quarticconjugate import discriminants
from quartictwopairs import averages, square_at


@cache
def cap(f,g):
    return F(2,5) if f==8 else F(16,33) if g==8 else F(4,7)


@cache
def mass(f,g):
    return 1-F(2,f)-F(1,g)


def prefixes():
    for f in range(8,40):
        for g in range(8,40):
            s=mass(f,g)-F(1,g)
            if s>=F(69975,10**5):break
            for d in discriminants(f):
                for p in high():
                    if s<=upper(p,cap(f,g)):yield f,d,g,p


def large(f,d,g,p):
    s=mass(f,g)-F(1,CUT)
    c=cap(f,g)
    if s>upper(p,c):return
    for a,b in product(averages(f,d),indicators(g,1)):
        q=1-F(a,f)-F(b,g)
        u=max(2*s-1,q-F(29,1000))
        v=q+F(29,1000)
        if u>v:continue
        if prices(p,s,u,max(s+(u-1)/2,5*s-2*v-2),c):
            yield (f,d,g,ds(p),a,b)


def candidates(f,d,g,p):
    e=mass(f,g)-upper(p,cap(f,g))
    H=min(CUT-1,int(1/e)) if e>0 else CUT-1
    a=cyclic(p)
    for j in range(1,a+1,2):
        if a%j:continue
        for k in (1,2):
            r=k*oddpart(abs(d)*g*j)
            for t in range(1,isqrt(H//r)+1):
                h=r*t*t
                if h>=g:yield h


def partners(B,k,l,common):
    # Residues of l times the reciprocal sums of local factors.
    if not B:return k==0
    if len(B)<k or (len(B)-k)%2:return False
    x,r,f=B[0]
    if k and not (x+common)%l and not (r and l==3):
        if partners(B[1:],k-1,l,common):return True
    for i,(y,t,h) in enumerate(B[1:],1):
        if (x+y)%l or (r and t and f+h<2*l*l):continue
        if partners(B[1:i]+B[i+1:],k,l,common):return True
    return False


def arithmetic(f,d,g,h,p):
    a=cyclic(p)
    disc=prod(ds(p))
    s=mass(f,g)-F(1,h)
    if ordp(abs(d)*g*h*disc)%2:
        if any(r%2 for r in ds(p)):return False
        if a==1 and any(r%8==0 for r in (f,g,h)):return False
    if (g%4==2)+(h%4==2)==1:
        if not ((d%8==1 and f%4==2) or (d%8==0 and f%8==4)):return False
    for l in factors(f*g*h):
        if l==2:continue
        if not square_at(a*abs(d)*g*h,l):return False
        n=max(ordp(r,l) for r in (f,g,h))
        if ordp(s.denominator,l)!=n:return False
        e=4 if a%l==0 else 2 if disc%l==0 else 1
        B=[]
        for r,m in ((f,2),(g,1),(h,1)):
            if ordp(r,l)!=1:continue
            j=m if d%l==0 else 1
            B.extend([(j*pow(r//l,-1,l)%l,m==1,r)]*(m//j))
        u=s.numerator*pow(4*(s.denominator//l**n),-1,l)%l
        if not partners(B,4//e if n==1 else 0,l,e*u):return False
    return True


@cache
def one_nine_costs(p):
    # Upper bounds on the sum of the three nonconstant contributions.
    out=[]
    for l,n in TWO:
        V=tuple(root(H2(a,l,n)) for a in p)
        if prod(ds(p))%3==0:
            if cyclic(p)!=1:return []
            L=sum(v*(F(1,2) if a[0]%3 else 1) for a,v in zip(p,V))
        else:
            L=F(5,6)*sum(V)-(V[0] if cyclic(p)>1 else min(V))/3
        out.append((l,n,L+EPS))
    return out


def values(f,d,g,h,p):
    s=mass(f,g)-F(1,h)
    P=[n for n in (f,f,g,h) if n%3==0]
    for a,b,c in product(averages(f,d),indicators(g,1),indicators(h,1)):
        q=1-F(a,f)-F(b,g)-F(c,h)
        t=1+q-2*s
        if t<0 or q>1:continue
        if t==0 and any(n&(n-1) for n in (f,g,h)):continue
        if t*(3-t)<2*F(a-4,f)**2+4*(F(b-2,g)**2+F(c-2,h)**2):continue
        if q*q+2*F(a,f)**2+4*(F(b,g)**2+F(c,h)**2)>1:continue
        if q*q/s+F(a*a,2*f)+F(b*b,g)+F(c*c,h)>8:continue
        r=max(s+(q-1)/2,5*s-2*q-2)
        if not P:r=max(r,s)
        if P in ([9],[9,9]):
            assert f%3
            if ds(p)==FIFTEEN:continue
            if len(P)==1 and any(l*s+n*q>t for l,n,t in one_nine_costs(p)):continue
        if prices(p,s,q,r,cap(f,g)):yield a,b,c


def stronger(f,d,g,h,p,a,b,c):
    D=ds(p)
    if f==10:
        if a%4 or D==FIFTEEN:return False
        if D in ((5,20,20),(5,35,35)):return False
    if f==8:
        assert g in (8,9)
        if D==FIFTEEN and g*h%3==0:return False
        if not split(p):
            if g==8 and (4+g-a+2*b)%8:return False
            if h%2==0 and (4+h-a+2*c)%8:return False
        s=mass(f,g)-F(1,h)
        q=1-F(a,8)-F(b,g)-F(c,h)
        r=s+(q-1)/2
        if a==4:
            if g==8:
                r+=F(1,6)
                if b==0:r=max(r,5*s-2*q-2+F(1,6))
                if b==2:r=max(r,s+(q-1)/2+F(3,10))
            else:r+=F(5,24)
        if not prices(p,s,q,r,cap(f,g)):return False
    return True


def sieve():
    L=[]
    S=Counter()
    R=defaultdict(set)
    for f,d,g,p in prefixes():
        L.extend(large(f,d,g,p))
        for h in candidates(f,d,g,p):
            if not arithmetic(f,d,g,h,p):continue
            for a,b,c in values(f,d,g,h,p):
                S[f]+=1
                if stronger(f,d,g,h,p,a,b,c):
                    R[f,d,g,h].add((ds(p),a,b,c))
    return sorted(L),S,R


def verify_large(L):
    A={(f,abs(d),g,t,a,b) for f,d,g,t,a,b in L}
    assert len(L)==14 and A=={(8,8,8,FIFTEEN,4,0),(8,8,8,FIFTEEN,4,2),
         (8,8,9,FIFTEEN,4,1),(8,8,9,(5,20,20),4,1),
         (8,8,10,FIFTEEN,4,0),(8,8,11,FIFTEEN,4,1),
         (10,5,8,FIFTEEN,6,0),(10,5,9,FIFTEEN,4,1)}
    for p in high():
        if ds(p) not in (FIFTEEN,(5,20,20)):continue
        g=8 if ds(p)==FIFTEEN else 9
        s=mass(8,g)-F(1,CUT)
        q=F(1,2)-F(g==9,g)-F(29,1000)
        r=s+(q-1)/2+(F(1,6) if g==8 else F(5,24))
        assert not prices(p,s,q,r,F(2,5))


B=(2,1,1)
I=tuple(range(3))
EDGES=((0,1),(0,2),(1,2))


def matrices(n,M=None,w=(2,1,2)):
    # Rows of orbit means scaled by n_i. If M is given, form V instead of S.
    V=M is not None
    w=w if V else (1,1,1)
    def steps(i,j):
        d=gcd(n[i],n[j])
        if V and d%2:return [(M[i][j],M[j][i])]
        s=d//2 if V else d
        return [(x*n[i]//s,x*n[j]//s) for x in range(1-s,s)]
    a=[[0]*3 for i in I]
    for z in product(*(steps(i,j) for i,j in EDGES)):
        for (i,j),(x,y) in zip(EDGES,z):
            a[i][j]=x
            a[j][i]=y
        for i in I:
            m=n[i]-4*w[i]-sum(B[j]*a[i][j] for j in I if j!=i)
            if m%B[i]:break
            a[i][i]=m//B[i]
            if V and ((n[i]%2==0 and a[i][i]%2) or
                      (n[i]%2 and a[i][i]!=M[i][i])):break
            if B[i]*(4*w[i]**2+sum(B[j]*a[i][j]**2 for j in I))>n[i]**2:
                break
        else:
            yield tuple(tuple(row) for row in a)


def compatible(n,M,N,w=(2,1,2)):
    v=0
    m=1
    rows=M+N
    c=(1,1,1)+w
    for i,b in enumerate(rows):
        for j,d in enumerate(rows[:i+1]):
            if i%3==j%3==0:continue
            D=n[i%3]*n[j%3]
            k=c[i]*c[j]
            u=-sum(B[z]*n[z]*b[z]*d[z] for z in I)-k*v
            a=gcd(D,k*m)
            if u%a:return False
            t=D//a
            v+=m*(u//a*pow(k*m//a,-1,t)%t)
            m*=t
    return True


def run():
    L,S,R=sieve()
    verify_large(L)
    print("One quadratic pair, long prefixes",len(L))
    print("  short range, first count by pair length",sorted(S.items()))
    print("  with local and rotation refinements")
    assert S=={8:8434,10:1703,12:16,15:3,16:3}
    assert len(R)==19
    for k,v in sorted(R.items()):
        print("  ",k,sorted(v))
    for n,b in (((12,9,12),58),((8,9,36),23)):
        count=0
        for M in matrices(n):
            for N in matrices(n,M):
                count+=1
                assert not compatible(n,M,N)
        print("  orbit matrices",n,count,"compatible",0)
        assert count==b


if __name__=="__main__":run()
