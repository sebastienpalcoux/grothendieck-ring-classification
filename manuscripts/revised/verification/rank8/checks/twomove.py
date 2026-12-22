"""Moving shared rows, with two extra labels.

Every upper enclosure of a square root is rational. See tworanges
for the convention on x and the vacuum record (n,K,P).
An additional pair is written F=b P_i with B_i=m. Its mass,
indicator mean and variance are z,U,W. Index zero denotes >32.
"""
from math import isqrt, gcd, lcm
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from functools import cache
from collections import Counter
from tworanges import records, idx, ekey, common, FT, root, eps
from twostatic import small, quadr, dot
from twoforms import sf, ord2, v2
from twoextra import evaluations, modes, square
from integral import divisors


def initial(x):
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    if B==4 and e==1 and ((j-h//2+2)%4 or (k-H//2+2)%4):
        return False
    return True


def split_tests(x,t):
    # Available squared cost for S on further moving pairs.
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    n,K,P=t
    y=s*s-Q(1,10**7)
    if n:
        T=idx(c)[n-1][1]
        y=s*s*(T-2)/(T+2)
    if not e:
        T=idx(c)[h-1][1]
        y+=s*s*(T-2)/(T+2)
    return Q(1,c)-y


@cache
def fixed(c,G):
    return tuple(x for x in divisors(2*G) if x>4 or x==3 and c%3!=2)


def orbits(f,g,M,m):
    A=sf(f*g*M*m)
    if A==1:
        yield 1
    if f==g:
        for d in quadr(f)[1:]:
            if sf(abs(d))==A and (d>0 or square(Q(f,-d))):
                yield d


def local(x,f,g,d):
    c,M,B,h,H=x[:5]
    if d!=1:
        return True
    if not x[8] and (H%f or H%g):
        return False
    if c==8 and f==5 and g<=20:
        return False
    if c==5 and (ord2(f)==1)!=(ord2(g)==1):
        return False
    return True


def eval_static(c,f,g,R,d):
    # For d=c the last two entries in v give the integer part and
    # difference coefficient, otherwise they are two evaluations.
    def choices(x):
        if x%2:
            return [1]
        t=isqrt(int(x*R))
        return range(-t+t%2,t+1,2)
    if d!=c or f%2:
        for a,b in product(choices(f),choices(g) if d==1 else [0]):
            if d!=1:
                b=a
            if f==g and a>b:
                continue
            A=R-Q(a*a,f)-Q(b*b,g)-2*(d<0)
            if A>=0:
                yield Q(a,f)+Q(b,g),A,(a,b)
        return
    h=isqrt(int(f*R/2))
    for a in range(-h,h+1):
        for b in range(isqrt(int(2*f*R/c))+1):
            if b*c%2 or (a*a-b*b*c//4)%2:
                continue
            A=R-Q(4*a*a+c*b*b,2*f)
            if A>=0:
                yield Q(2*a,f),A,(a,b)


def one_triangle(x,t,z,p):
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    a=Q(1,2)-s
    T=FT[c][0]
    for v,(y,C) in zip(t[2],modes(c)):
        if y<0:
            continue
        E=Q(C*C,c)-v
        if ((y+(1-q)/a)*z > root(E*(T+2)/(T-2))
                +root(z*(R-(1-q)**2/a)*(Q(4,T-2)+p/a))):
            return False
    return True


def static_part(x,rows):
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    G,g0,l=common(x)
    for f,g in combinations_with_replacement(fixed(c,G),2):
        if f!=g and sf(f*g) not in (1,FT[c][1]):
            continue
        p=Q(1,f)+Q(1,g)
        z=Q(1,2)-s-p
        if z<=0 or G*z%1:
            continue
        L=lcm(f,g,l)
        ns=[]
        for t in rows:
            n,K,P=t
            if n:
                if n==1 or K%L or e and (idx(c)[n-1][1]-2)%(2*L):
                    continue
            elif e and not small(c,M,s,g0,L):
                continue
            if one_triangle(x,t,z,p):
                ns.append(t)
        if not ns:
            continue
        for m in sorted({1,FT[c][1]}):
            for d in orbits(f,g,M,m):
                if not local(x,f,g,d):
                    continue
                for y,A,v in eval_static(c,f,g,R,d):
                    if q==2*s and d==1 and v!=(2,2):
                        continue
                    U=1-q-y
                    W=z*A-U*U
                    if W<0 or G*U%1 or not square(m*W/c):
                        continue
                    H0=Q(j,h)**2+Q(k,H)**2 if e==1 else (1-q)**2/2
                    if q*q+2*H0+U*U>1:
                        continue
                    yield ns,f,g,z,m,d,U,W,v


def one(x,rows):
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    for ns,f,g,z,m,d,U,W,v in static_part(x,rows):
        for n,K,P in ns:
            vel=2*ord2(K)+(M%2==0) if n else ekey(c,M,s)
            if vel is None and B==6:
                vel=2*ord2(H)+(not e and M%2==0)
            if B==6 and d>0 and 2*max(ord2(f),ord2(g))>vel-2:
                continue
            if n and (s*(idx(c)[n-1][1]-(2 if e else idx(c)[h-1][1])))%4:
                continue
            S=split_tests(x,(n,K,P))
            if not n:
                if (B==6 and c in (5,8,12) and (m==1 or c==8)
                        and 2*(1-v2(z))+(m%2==0)>vel-2):
                    pass
                elif S>=z*z-Q(1,10**7) and all(
                    c*(w0+max(0,abs(a*z+U)-eps)**2)<=u*u
                    for w0,(a,u) in zip(P,modes(c))):
                    yield (x,f,g,m,d,U,W,v,0,0,0,0)
            for i,T,L,C in idx(c):
                if (n and i>=n) or L!=m or S<z*z*(T-2)/(T+2):
                    continue
                if e and (z*(T-2))%1:
                    continue
                if n:
                    T0=idx(c)[n-1][1]
                    if (s*(T0-2)+z*(T-2))%1 or (z*(T-2)*(T0-T))%1:
                        continue
                for b,Y in evaluations(c,i,L,z,U,W):
                    if n and (K%b or K*M%(b*m)):
                        continue
                    if B==6 and 2*ord2(b)+(m%2==0)>vel-2:
                        continue
                    if all(c*(p0+y0)<=u*u for p0,y0,(_,u) in zip(P,Y,modes(c))):
                        yield x,f,g,m,d,U,W,v,i,b,n,K


def shortest(x,t):
    # Bound both indices below by the smaller one. Stop at the first
    # failure, since the right hand side decreases with that index.
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    n,K,P=t
    a=Q(1,2)-s
    if not n and e and not small(c,M,s,common(x)[1],common(x)[1]):
        return
    for i,T,m,C in idx(c):
        if n and i>=n:
            return
        for v,(p,u) in zip(P,modes(c)):
            E=Q(u*u,c)-v
            if abs(p*a+1-q)>root(2*E*(T+2)/(T-2))+2*root((a*R-(1-q)**2)/(T-2)):
                return
        yield i
    # The loop must have stopped by the above inequality or the
    # known vacuum index. There is no unchecked large-index case.
    assert n


def repeated(x,t,i):
    # Single four-element orbit. The two evaluations at F agree.
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    n,K,P=t
    _,T,m,C=idx(c)[i-1]
    z=(Q(1,2)-s)/2
    b=C/z
    if b%1 or n and (K%b or K*M%(b*m)):
        return
    if split_tests(x,t)<2*z*z*(T-2)/(T+2):
        return
    for loss in (0,4):
        U=(1-q)/2
        W=z*(R-loss)/2-U*U
        if W<0 or not square(m*W/c) or not square(W*(T-2)):
            continue
        if b*m%2 and U!=z:
            continue
        xi=Q(isqrt(W.numerator*W.denominator*(T-2)),W.denominator)
        for y in sorted({xi,-xi}):
            if ((2*U+y)/z)%1:
                continue
            if all(c*(p+2*((a*z+U)**2*(T-2)-4*(a*z+U)*y+4*W)/(T+2))<=v*v
                   for p,(a,v) in zip(P,modes(c))):
                yield x,t,i,int(b),loss,U,W


def first(x,t,i):
    # Two K-pairs. Enumerate the evaluation at the smaller index and
    # recover the variance and mean at the second by subtraction.
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    n,K,P=t
    _,T,m,C=idx(c)[i-1]
    L=isqrt(m*(T-2)//c)
    G=common(x)[0]
    S=split_tests(x,t)
    a=Q(1,2)-s
    for b in divisors(C*G):
        if b*b*m%c or b*m*C%c:
            continue
        if n and (K%b or K*M%(b*m)):
            continue
        z=Q(C,b)
        Z=a-z
        if Z<=0 or Z*G%1 or S<(z*z+Z*Z)*(T-2)/(T+2):
            continue
        if c==5 and i%3 and b%2==0 and v2(a)<0:
            continue
        if B==6 and c in (5,8) and 2*ord2(b)+(m%2==0)>ekey(c,M,s)-2:
            continue
        B2=sf(c*m*M)
        if B2 not in (1,FT[c][1]):
            continue
        t0=isqrt(int(b*b*m*z*R/c))
        # At odd norm the second evaluation is F/sigma(F), not
        # necessarily one. At inert two this is u^i on the larger
        # codegree. Keeping just the necessary mean U=z is enough.
        for l in range(-t0,t0+1):
            W=Q(c*l*l,b*b*m)
            q0=l*c*L//m
            ub=isqrt(int((z*R-W)*4*b*b))
            ll=(q0-ub+C-1)//C
            rr=(q0+ub)//C
            for p in (range(ll,rr+1) if b*m%2 else range(ll+ll%2,rr+1,2)):
                if (p*p-c*l*l)%(4 if b*m%2 else (8 if c%2==0 else 16)):
                    continue
                U=Q(C*p-q0,2*b)
                if b*m%2 and U!=z:
                    continue
                V=1-q-U
                if G*U%1 or G*V%1:
                    continue
                W2=Z*(R-(W+U*U)/z)-V*V
                if W2<0 or not square(B2*W2/c):
                    continue
                ST=tuple(x0+((u*z+U)**2*(T-2)-4*(u*z+U)*(p*z-2*U)+4*W)/(T+2)
                         for x0,(u,t0) in zip(P,modes(c)))
                if any(c*x0>t0*t0 for x0,(u,t0) in zip(ST,modes(c))):
                    continue
                if any(abs(u*Z+V)>root((Q(t0*t0,c)-x0)*(T+2)/(T-2))+2*root(W2/(T-2))
                       for x0,(u,t0) in zip(ST,modes(c))):
                    continue
                yield b,Z,B2,V,W2,ST


def second(x,t,i,b,Z,B2,V,W2,ST):
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    n,K,P=t
    _,T,m,C=idx(c)[i-1]
    z=Q(C,b)
    S=split_tests(x,t)-z*z*(T-2)/(T+2)
    if not n and Z*Z-Q(1,10**7)<=S and all(
            c*(x0+max(0,abs(a*Z+V)-eps)**2)<=v*v
            for x0,(a,v) in zip(ST,modes(c))):
        yield 0,0
    for j2,T2,A2,C2 in idx(c):
        if j2<i or n and j2>=n or B2!=A2 or S<Z*Z*(T2-2)/(T2+2):
            continue
        b2=C2/Z
        if b2%1:
            continue
        b2=int(b2)
        if n and (K%b2 or K*M%(b2*B2)):
            continue
        if c==5 and (b%2==0 and i%3!=0)!=(b2%2==0 and j2%3!=0):
            continue
        if e and (z*(T-2)+Z*(T2-2))%1:
            continue
        if n and (s*(idx(c)[n-1][1]-2)+z*(T-2)+Z*(T2-2))%1:
            continue
        for _,Y in evaluations(c,j2,A2,Z,V,W2,paired=True):
            if all(c*(x0+u)<=v*v for x0,u,(a,v) in zip(ST,Y,modes(c))):
                yield j2,b2


def ray(c,n,k):
    _,T,M,C=idx(c)[n-1]
    return k*M*C,k*isqrt(M*(T-2)//c),k*k*M


@cache
def dimensions(c,n,k):
    T,L,E=ray(c,n,k)

    def choices(w):
        # The variable is p for weight two, half of a fixed
        # dimension for weight four. Bound the individual square
        # terms in the three dimension equations.
        for t in range(isqrt((T-8)//w)+1):
            for l in range(isqrt((T//c)//w)+1):
                if (t-c*l)%2:
                    continue
                if l==0 and (t<=2 if w==2 else t==0):
                    continue
                N=(t*t-c*l*l)//4
                if not N or E%N or w==2 and (N%2!=1 or t%2):
                    continue
                if (T*t-c*L*l)%(2*N) or (L*t-T*l)%(2*N):
                    continue
                if ((T*t-c*L*l)-c*(L*t-T*l))%(4*N):
                    continue
                yield t,l

    P=list(choices(2))
    A=list(choices(4))
    out=[]
    for v in combinations_with_replacement(A,4):
        a=sum(x*x*4 for x,y in v)+8
        b=sum(y*y*4 for x,y in v)
        d=sum(x*y*4 for x,y in v)
        for x,y in P:
            if a+2*x*x!=T or b+2*y*y!=T//c or d+2*x*y!=L:
                continue
            out.append(((2,x,*(2*z for z,w in v)),(0,y,*(2*w for z,w in v))))
    return out


def signs(x,n,k):
    c,M,B,h,H,j,l,r,e,s,q,D,w,R=x
    T,L,E=ray(c,n,k)
    for a,b in dimensions(c,n,k):
        for ep in product([1],[1,-1] if B==4 else [0],*[[-1,1]]*4):
            t,u=dot(a,ep),dot(b,ep)
            if t*T-c*u*L==2*E*q and c*u*u==w*E:
                yield a,b,ep


def rational_row(a,b,ep,f,v):
    bound=isqrt(f-2)
    p=isqrt((f-2)//2)
    for y in product(range(-p,p+1),*([range(-bound,bound+1)]*4)):
        z=(1,)+y
        if dot(z,z)!=f or dot(a,z) or dot(b,z) or dot(ep,z)!=v:
            continue
        t=sum(i%2 for i in y[1:])
        if not t or any(l%2 and f//l%4==t%4 and f//l>=t for l in divisors(f)):
            return True
    return False


def run():
    a=[(x,ns) for x,ns in records() if initial(x)]
    rows=[u for x,t in a for u in one(x,t)]
    key=Counter((x[0],x[2],n,k,i,b,f,g) for x,f,g,m,d,U,W,v,i,b,n,k in rows)
    print("One moving pair, prior to dimensions",sorted(key.items()))
    assert len(rows)==11
    out=[]
    for x,f,g,m,d,U,W,v,i,b,n,k in rows:
        assert n>i>0 and d>0
        for u,t,ep in signs(x,n,k):
            if d==1 and not all(rational_row(u,t,ep,o,l) for o,l in zip((f,g),v)):
                continue
            assert x[:7]==(5,1,4,16,20,6,4)
            assert dot(u,ep)==132 and (n,k)==(6,160)
            out.append((f,g,n,k,dot(u,ep)))
    print("After dimensions and rational rows",out)

    z=[(x,t,i) for x,ns in a for t in ns for i in shortest(x,t)]
    print("Shortest indices",sorted(Counter((x[0],i) for x,t,i in z).items()))
    L=[(x,t,i,b) for x,t,i in z for b in first(x,t,i)]
    print("Two quadratic orbits, first pair",len(L))
    remainders=set()
    for x,t,i,b in L:
        for j,B2 in second(x,t,i,*b):
            assert t[:2] in ((3,12),(3,20)) and (i,j)==(1,1)
            if t[1]==12:
                assert x[:7]==(5,5,4,3,12,4,4)
                assert tuple(sorted((b[0],B2)))==(4,12)
            else:
                assert x[:5] in ((5,5,4,3,20),(5,5,6,3,20))
                assert (b[0],B2)==(5,5)
            remainders.add((x[0],12-x[2],t[0],t[1],i,j,min(b[0],B2),max(b[0],B2)))
    print("Two quadratic orbits, both pairs",sorted(remainders))
    assert dimensions(5,3,12)==[((2,4,2,2,6,6),(0,2,2,2,2,2))]
    assert dimensions(5,3,20)==[((2,4,4,4,8,8),(0,2,0,0,4,4))]
    quartets=[]
    for x,t,i in z:
        for _,_,_,b,loss,U,W in repeated(x,t,i):
            n,k=t[:2]
            quartets.append((x[0],12-x[2],n,k,i,b,loss))
            assert not loss and n
            if (x[0],n,k)==(5,3,20):
                assert x[:5] in ((5,5,4,3,20),(5,5,6,3,20))
                assert (i,b)==(1,5)
            elif x[0]==8:
                assert not list(signs(x,n,k))
            else:
                assert x[0]==5 and dimensions(5,n,k)==[((2,4,2,4,6,8),(0,2,2,0,2,4))]
    print("Single quartic orbit",sorted(quartets))


if __name__=="__main__":
    run()
