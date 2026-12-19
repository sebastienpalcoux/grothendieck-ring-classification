"""The two shared characters with rational codegrees."""
from math import isqrt,gcd,lcm
from itertools import product
from functools import cache
from fractions import Fraction as Q
from collections import Counter
from integral import divisors, factors
from twoforms import ord2
from twoextra import square, seq
from tworanges import root
from tristatic import fieldrange, fundamentalpair, fundamentalunit, traces, sf
from trizero import missed,rational
from tritwo import upper
from triplane import frames, products, dimensions


@cache
def parts(cap):
    return sorted({sf(2*c*N) for c in fieldrange(cap) for N in fundamentalpair(c)})


@cache
def discriminants(h):
    out=[1]
    for d in divisors(2*h):
        if d>h:continue
        if d==4 and h//4*4==h and square(h//4):
            out.append(-d)
        if d>1 and (d%4==1 or (d%4==0 and d//4%4==2)) and all(
            p%4!=3 and r==1 for p,r in factors(d if d%4 else d//4)):
            out.append(d)
    return tuple(out)


def large(a,b,shared=False):
    # Square classes of the last codegree. If a=b are shared,
    # there may also be a quadratic field.
    s=Q(1,2)-Q(1,a)-Q(1,b)-Q(1,200)
    cap=int(1/(s*s-Q(4,200**2)))
    assert cap<200
    for d in discriminants(a) if shared and a==b else (1,):
        for y in parts(cap):
            m=sf(y*a*b*abs(d))
            for z in range(1+isqrt(199//m),1+isqrt(29999//m)):
                yield m*z*z


def dimensionsets():
    for f in range(5,200):
        # l large, or l small and h large
        for h in range(f,200):
            if (h%4==2)!=(f%4==2):continue
            for l in range(6,200,2):
                if l%4==0 or l%12==6:
                    yield f,l,h
            for l in set(large(f,h,True)):
                if l%4==0 or l%12==6 and l<312:
                    yield f,l,h
        for l in range(6,200,2):
            if l%4 and l%12!=6:continue
            for h in set(large(f,l)):
                if (h%4==2)==(f%4==2):
                    yield f,l,h


@cache
def first(c,N,g):
    t=fundamentalunit(c)
    # Use the trace recurrence modulo g, tracking the index modulo six.
    a,b=2%g,t%g
    for i in range(1,30):
        if (b-2)%g==0 and (not t%2 or i%3==0):
            if (fundamentalpair(c)[i%2])==N:return traces(c)[i]
        a,b=b,(t*b-a)%g
        if i%6==0 and (a,b)==(2%g,t%g):return None
    raise AssertionError


@cache
def matches(F,cap):
    return tuple((c,N) for c in fieldrange(cap) for N in set(fundamentalpair(c))
                 if square(F*c*N))


def spectra():
    for f,l,h in dimensionsets():
        L=lcm(4,f,l,h)
        A=L//2-L//f-L//l-L//h
        if A<=0 or 4%gcd(A,L):continue
        if L%16==0 and A%4==0:continue
        if 5*(A*A-4)>L*L:continue
        cap=5*L*L//(A*A)
        if A>2:cap=min(cap,L*L//(A*A-4))
        m=sf(sf(f)*sf(l)*sf(h)*2)
        for d in discriminants(f) if f==h else (1,):
            for c,N in matches(sf(m*abs(d)),min(cap,4095)):
                if c*(A*A*N-4)>L*L*N:continue
                if gcd(N,L>>ord2(L))!=1:continue
                if l==6 and f!=h and c%3==2 and (f%3 or h%3 or f==12 or h==12):continue
                t=first(c,N,gcd(24,L//2 if c in (8,12) and not l%4 else L))
                if t is None or c*A*A*(t-2)>L*L*(t+2):continue
                yield f,l,h,c,N,d,t


@cache
def evaluations(f,h,d,E):
    if d!=1:
        if f%2:return ((1,1),)
        return tuple((b,b) for b in range(-isqrt(f*E//2),isqrt(f*E//2)+1))
    if f%4==2:
        return tuple((b,y) for b in range(-isqrt(f*E)//2*2,isqrt(f*E)+1,2)
                     for y in [1+(1-b)*Q(h,f)] if y%2==0)
    return tuple(product(rational(f,E),rational(h,E)))


def moments(R):
    f,l,h,c,N,d,t=R
    L=lcm(4,f,l,h)
    u=Q(1,f)+Q(1,h)
    z=Q(1,2)-u
    s=z-Q(1,l)
    p=min(s/t,2/(s*L*L*N))
    hi=upper(c,s,p)
    L1=s*s+Q(2,f*f)+Q(2,l*l)+Q(2,h*h)+Q(3,16)+Q(l%4!=0,144)+2*z*z/3
    if L1>=Q(5,6):return
    lo=max(3*L1-Q(5,6)-s,Q(5,21)-2*s,2*s-Q(1,3),
           -Q(5,3)+4*s+2*(Q(2,3)-s)**2/(Q(5,6)-L1))
    if lo>hi:return
    for E in ((2,) if l%4 else (2,4)):
        X=missed(l,E)
        if not X:continue
        if 1-Q(max(X),l)-root(2*E*u*z)>hi:continue
        for b,y in evaluations(f,h,d,E):
            r=b*Q(1,f)+y*Q(1,h)
            a=b*b*Q(1,f)+y*y*Q(1,h)
            if a+r*r/z>E or 1-Q(max(X),l)-r>hi:continue
            cost=2*b*b*Q(1,f*f)+2*y*y*Q(1,h*h)+2*r*r/3
            for x in X:
                q=1-Q(x,l)-r
                if q>hi or q<lo:continue
                t2=2 if l%4 and x<1 else 0
                if q*q+Q(2*x*x,l*l)+cost+Q(t2*t2,9)>1:continue
                for m in (2,0) if E==2 and not l%4 else (0,):
                    R0=10-E-t2-m-2*(d<0)
                    W=s*(R0-a-Q(x*x,l))-q*q
                    if W<0:continue
                    if c!=d and not square(W*c*N):continue
                    yield E,b,y,x,q




def act(V,r,Z):
    # Compare the trace on differences with those on sums mod two.
    for i in range(1,5):
        m=0
        for _,d,a,b in V[1:]:
            m+=a[i]
        d0=0
        for j in (3,4):
            x,y=Z[tuple(sorted((i,j,j)))]
            d0+=x+y*r
        if (d0-m)%2:return False
    return True


def solve(z,counts):
    f,l,h,c,B,d=z
    L=lcm(4,f,l,h)
    s=Q(1,2)-Q(1,l)-Q(1,f)-Q(1,h)
    for V,H,v,N,Delta in frames(l,f,h,d,True):
        if not square(Delta*c*B):continue
        if d<0:
            q=V[1][3]
            if q[:3]!=(0,0,0) or q[3]!=-q[4]:continue
        counts['planes']+=1
        if sum(bool(x) for x in v[3:])==1 and not any(v[:3]):continue
        out=products(V,s,H,v,N,l%4!=0)
        if not out:continue
        counts['products']+=1

        for n,k,r,tr,nm in dimensions(c,B,L,s,V,H,v,N,Delta,out,counts):
            if l%4 and Delta*r*r%(4*L):continue
            if c not in (8,12) and Delta*r*r%(4*L):continue
            if fundamentalunit(c)%2 and n%3:continue
            if any(tr[j]%2 or nm[j]%4 or not square(Q(tr[j]**2//4-nm[j],c)) for j in (3,4)):continue
            if not act(V,r,out[2]):continue
            if not any(moments(z+(2+Delta*r*r//4,))):continue
            counts['actions']+=1
            if f==h==7:
                j=next(i for i in (3,4) if V[1][2][i]==-1)
                assert V[1][2][1:3]==(0,0) and V[1][2][7-j]==2
                for key in ((1,1,j),(2,2,7-j)):
                    x,y=out[2][key]
                    assert (x+r*y)%2==1
                continue
            assert all(item[1]==1 for item in V)
            ids=(1,2,3,4) if tr[3]<tr[4] else (1,2,4,3)
            dims=tuple((tr[j],nm[j]) for j in ids)
            rows=tuple(sorted((L0,)+tuple(row[j] for j in ids)
                                for L0,_,row,_ in V))
            yield c,n,k,dims,rows,V[0][0],V[0][2][1]


def extras(k,c,n,f,l,h):
    # D = k p, p a totally positive unit. First entry
    # fixed by the rational column; the other two have
    # matching dyadic parity and may be interchanged.
    m=Q(1,2)-Q(1,f)-Q(1,h)
    e=ord2(k)
    for g in divisors(k):
        if g%4 or ord2(g)==e:continue
        r=m-Q(1,g)
        if r<=0:continue
        for b in divisors(k):
            if b%2:continue
            odd=ord2(b)==e
            if 1>r*b:continue
            if r*b>1:
                a=b/(r*b-1)
                if a>=b and k%a==0 and a%2==0 and (ord2(int(a))==e)==odd:
                    a=int(a)
                    if a==b or (a%4==b%4==0 and square(c*l*a*b*g)):
                        yield odd,(g,b,a)
            for i,(T,B,C) in enumerate(seq(c)[1:],1):
                if C>k:break
                if (k//b)%B or Q(C,b)!=r:continue
                if not square(l*g*B):continue
                if odd and i==n and b==k:
                    yield odd,(g,'central')
                else:
                    yield odd,(g,(i,b))
            else:raise AssertionError


def run():
    C=Counter()
    data=set()
    for rec in spectra():
        C['spectra']+=1
        if not any(moments(rec)):continue
        C['moments']+=1
        data.update(solve(rec[:6],C))
    print('Commuting fixed points, static',sorted(C.items()))
    packages=set()
    for c,n,k,dims,rows,l,a in sorted(data):
        print('Fixed table',c,n,k,dims,rows,'missed',l,a)
        if k in (80,272) and (l,a)!=(8,1):continue
        if k==32 and a==1:continue
        rest=[row[0] for row in rows]
        rest.remove(l)
        f,h=rest
        for odd,entry in extras(k,c,n,f,l,h):
            packages.add((k,odd,entry[0],entry[1]=='central'))
    print('Three extras, k, odd dimensions, first denominator, lift',sorted(packages))
    assert len(data)==9


if __name__=='__main__':
    run()
