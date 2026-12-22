"""Two distinct fixed supplementary lengths over Fibonacci.

Tuples are coefficients of 1,phi.  In the interval calculation the
integer x denotes x/H.  Endpoints used as upper bounds are rounded up,
and all intervals are closed.  No numerical input comes from a census.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt, lcm
from fibquad import ZERO, ONE, N, ROOT, add, scale, mul, div, norm, conj, pos
from fibquad import integral, phi, full
from fibdual import sub, neg, sq, alpha, beta
from fibequal import (small, ints, fl, ceil, root, cross, dot,
                      primitive, best, independent, sqrtup)

H=10**9
A=fl(scale(alpha,H))
B=fl(scale(beta,H))
C=fl(scale(div(ONE,ROOT),H))
H2=H*H
E=H//1000


def up(n,d):
    return -((-n)//d)


def rad(n):
    return 1+isqrt(max(0,n))


def minsq(l,h):
    return 0 if l<=0<=h else min(l*l,h*h)


def hull(v,d):
    # Exact floor of H*v/d.
    a,b=v
    k=isqrt(5*(b*H)**2)
    return (H*(2*a+b)+(k if b>=0 else -k-1))//(2*d)


def ell(u,l,h,t=C):
    # First entry in [u-1,u+1], second in [l,h], target t within 4.
    return (2*minsq(u-1,u+1)+2*minsq(l,h)
            +minsq(t-u-h-5,t-u-l+5)<=(t+4)**2)


def large():
    # Both length norms at least 400^2. Split the four reciprocals.
    R=400
    W=H2//(5*R**2)
    count=0

    def f(l,h,a,b):
        return up((b+1)*(h+rad(3*h*(a+1-l))),a)

    def rec(l,h,j,k,q,t,p,b):
        nonlocal count
        count+=1
        # phi entries in [l,h],[j,k], conjugate entries in [q,t],[p,b]
        if l*q>W or j*p>W:
            return
        if l:
            t=min(t,up(W,l))
        if j:
            b=min(b,up(W,j))
        if q:
            h=min(h,up(W,q))
        if p:
            k=min(k,up(W,p))
        if l+j>t+b or q+p>h+k+C+1 or j>h:
            return
        if (2*minsq(q-h,t-l)+2*minsq(p-k,b-j)
                +minsq(q+p-h-k-C-1,t+b-l-j-C)>H2//5):
            return
        y,w,Y,U=f(l,h,A,B),f(j,k,A,B),f(q,t,B,A),f(p,b,B,A)
        m=min(y+w,C+1+Y+U,306*E+Y+w,306*E+U+y)
        M=min(Y+U,y+w,82*E+y+U,82*E+w+Y)
        K=5*(A-h-k)*(B-t-b)*R*R
        if min(A-h-k,B-t-b)>0 and K>4*H2:
            # t>=sqrt(1-4*H^2/K), h_i<=beta_i sqrt(3)
            a=isqrt(H2-up(4*H2**2,K))
            u=rad(up(12*H2**2,K))
            if min((H-h-k-m)*a-2*(B+1)*u,
                   (H-t-b-M)*a-2*(A+1)*u)>517*E*H:
                return
        v=[l,h,j,k,q,t,p,b]
        i=max(range(0,8,2),key=lambda a:H*(v[a+1]-v[a])//(v[a]+E))
        assert v[i]+1<v[i+1]
        v1=v[:]
        v[i]=v1[i+1]=(v[i]+v[i+1])//2
        rec(*v)
        rec(*v1)

    rec(0,84*E,0,84*E,0,308*E,0,308*E)
    return count


def possible(p,n,m,second=None,entry=None):
    """For a given first row of norm n require second norm >= m.
    With a second row of lengths, m is its actual norm.
    With an entry, both second moments are known too.
    """
    x,y,X,Y=p
    du=X-x
    dv=y-Y
    q=y+Y
    J=m if second is None else lcm(n,m)
    # Upper bound r>=sqrt(n*m)/Norm(Jideal), J=Norm(Jideal)
    r=rad(n*H2//m) if second is None else up(rad(n*m*H2),J)
    eps=E if second is None else 5*E

    def rec(l,h,j,k,w,W,u,U):
        # second row reciprocals z,Z and second entries w,u
        # intervals [l,h],[j,k],[w,W],[u,U]
        if 5*l*j*m>H2:
            return False
        if j:
            h=min(h,up(H2,5*m*j))
        if l:
            k=min(k,up(H2,5*m*l))
        h=min(h,A+1-x)
        k=min(k,B+1-X)
        if l>h or j>k or not ell(du,j-h,k-l):
            return False
        hh=rad(3*h*(A+1-l))
        kk=rad(3*k*(B+1-j))
        w0=(B*(l-hh))//(A+1) if l>=hh else ((B+1)*(l-hh))//A
        # The interval [-.184,.684] bounds the sum for M alone.
        # Its joint constraint with the first sum q is tested by ell below.
        w=max(w,w0,u-82*E,-184*E-U)
        W=min(W,up((B+1)*(h+hh),A),U+306*E,684*E-u)
        u0=(A*(j-kk))//(B+1) if j>=kk else ((A+1)*(j-kk))//B
        u=max(u,u0,w-306*E,-184*E-W)
        U=min(U,up((A+1)*(k+kk),B),W+82*E,684*E-w)
        if w>W or u>U:
            return False
        if not (ell(dv,w-U,W-u) and ell(q+1,w+u,W+U,H)):
            return False
        a=A-x-1-h
        b=B-X-1-k
        a1=A+1-x-l
        b1=B+1-X-j
        c=B-y-1-W
        d=A-Y-1-U
        c1=B+1-y-w
        d1=A+1-Y-u
        if c1+d1<max(2*(a+b)-H,H-2*(a1+b1),H//2-a1-b1):
            return False

        def split():
            v=[l,h,j,k,w,W,u,U]
            if max(h-l,k-j,W-w,U-u)<=eps:
                return True
            i=max(range(0,8,2),key=lambda i:(v[i+1]-v[i])*(2 if i<4 else 1))
            vv=v[:]
            v[i]=vv[i+1]=(v[i]+v[i+1])//2
            return rec(*v) or rec(*vv)
        if min(a,b)<=0:
            return split()
        K=5*a*b
        tl=isqrt(max(0,H2-up(4*H2**2,K*J)))
        th=max(0,H-up(4*r*H**3,(H+tl)*K))
        ta=rad(H2-tl*tl)
        tb=rad(H2-th*th)
        # h_i^2 = a_rel*(4 beta^2-alpha*sum y^2/x)-B_i^2
        ca=4*(B+1)**2-A*minsq(y,y+1)//(x+1)-A*minsq(w,W)//max(1,h)
        cb=4*(A+1)**2-B*minsq(Y,Y+1)//(X+1)-B*minsq(u,U)//max(1,k)
        if min(ca,cb)<0:
            return False
        ga=rad(up(a1*ca,A)-minsq(c,c1))
        gb=rad(up(b1*cb,B)-minsq(d,d1))

        def either(i,j,s,t):
            ma=max(0,c*i-ga*s,-c1*i-ga*s)
            mb=max(0,d*j-gb*t,-d1*j-gb*t)
            e=a*i
            f=b*j
            if (e+f+c*(i if c>=0 else H)+d*(j if d>=0 else H)
                        >731*E*H+ga*s+gb*t):
                return False
            return ((max(e+ma,f+mb)*100000<=51168*H2 and (e+f)*100000<=70712*H2)
                    or (15*(e*e+f*f)<=H2**2 and 15*(ma*ma+mb*mb)<=H2**2))

        def positive():
            if (2*minsq(4*du-dv-5,4*du-dv+5)
                +2*minsq(4*(j-h)-W+u,4*(k-l)-w+U)
                +minsq(3*C-4*du+dv-4*(k-l)+w-U-5,
                       3*C-4*du+dv-4*(j-h)+W-u+8)>9*H2//5):
                return False
            ma=max(0,c*tl-ga*ta,-c1*tl-ga*ta)
            e=a*tl
            return ((2*e+ma)*100000<=51168*H2 or
                    (15*e**2<=H2**2 and
                     15*(ma**2+max(0,4*e-up(77460*H2,100000))**2)<=H2**2))

        return ((positive() or either(tl,th,ta,tb) or either(th,tl,tb,ta))
                and split())

    if second is None:
        offset=rad(H2//(5*m))
        return rec(0,82*E+offset,0,306*E+offset,-H,H,-H,H)
    z,Z=second
    y0,y1=-H,H
    t0,t1=-H,H
    if entry is not None:
        y0,t0=entry
        y1,t1=y0+1,t0+1
    return rec(z,z+1,Z,Z+1,y0,y1,t0,t1)


def labels(R):
    # (norm, L, k, multiplier, floor x, floor x', v*norm)
    d=1
    while not pos(sub(phi(d),(R,0))):
        d+=1
    ans=[]
    for k in range(1-d,d):
        c=5 if k%2 else 1
        g=full((k,1))
        for m in range(1,1+isqrt(R*R//c)):
            n=m*m*c
            L=scale(g,m)
            if (n<9 and L!=(2,0)) or not (pos(sub(L,ONE)) and pos(sub(conj(L),ONE))):
                continue
            p=mul(conj(N),conj(L))
            w=-p[1]
            x=hull(p,5*n)
            X=hull(conj(p),5*n)
            if not -82*E-1<=X-x<=306*E+1:
                continue
            if n%5 and (w<=0 or 2*w>n or n%w):
                continue
            ans.append((n,L,k,m,x,X,w))
    return sorted(ans)


def sums(L,k,m):
    h=scale(sub(L,ONE),3)
    def fits(s):
        a=sub(h,sq(sub(s,ONE)))
        return a==ZERO or (pos(a) and pos(conj(a)))
    if m%2:
        s=phi(2*k)
        if fits(s):
            yield s
        return
    # |2a+2b phi-1| <= sqrt(h), also at the conjugate.
    lo,hi=sqrtup(h),sqrtup(conj(h))
    V=fl(div((lo+hi,0),scale(ROOT,2)))
    for b in range(-V,V+1):
        l=max(ceil(((1-lo)/2,-b)),ceil(((1-hi)/2-b,b)))
        u=min(fl(((1+lo)/2,-b)),fl(((1+hi)/2-b,b)))
        for a in range(l,u+1):
            s=2*a,2*b
            if fits(s):
                yield s


def moments(rec):
    n,L,k,m,x,X,w=rec
    for S in sums(L,k,m):
        b=mul(mul(N,conj(L)),S)
        if n%5 and b[1]%w:
            continue
        y=hull(b,5*n)
        Y=hull(conj(b),5*n)
        if (-82*E-1<=y-Y<=306*E+1 and -184*E-2<=y+Y<=684*E):
            yield S,y,Y


def rows(L,S):
    a=sub(L,ONE)
    b=sub(S,ONE)
    for x in small(a):
        y=sub(b,x)
        if pos(sub(scale(x,2),y)):
            continue
        t=root(sub(scale(sub(a,sq(x)),2),sq(y)))
        if t is None:
            continue
        if pos(neg(t)):
            t=neg(t)
        v=scale(sub(y,t),Q(1,2))
        if integral(v) and not pos(sub(x,v)):
            yield x,ints(v),ints(sub(y,v))


def short(cnt):
    for rec in labels(400):
        n,L,k,m,x,X,j=rec
        for S,y,Y in moments(rec):
            cnt['first']+=1
            p=x,y,X,Y
            if not possible(p,n,n):
                continue
            rr=list(rows(L,S))
            if not rr:
                continue
            cnt['rows']+=1
            R=2**((n.bit_length()+1)//2)
            while possible(p,n,R*R):
                R*=2
                assert R<=2**16
            yield n,L,S,p,R,rr


def pairs(data,cnt):
    @lru_cache(None)
    def moment_list(rec):
        return list(moments(rec))
    second=labels(max(e[4] for e in data))
    for n,L,S,p,R,rr in data:
        x,y,X,Y=p
        for rec in second:
            m,M,k,b,z,Z,v=rec
            if m>=R*R:
                break
            if (m,M)<=(n,L):
                continue
            if n%2==m%2==0 and ((n%16==4)!=(m%16==4)):
                continue
            if min(A-x-z,B-X-Z)<0 or not ell(X-x,Z-z-1,Z-z+1):
                continue
            if not possible(p,n,m,(z,Z)):
                continue
            cnt['pairs']+=1
            for W,w,U in moment_list(rec):
                if possible(p,n,m,(z,Z),(w,U)):
                    cnt['sums']+=1
                    yield L,S,rr,M,W


def extend(L,S,rr,M,W):
    a=sub(L,ONE)
    b=sub(S,ONE)
    f=sub(W,ONE)
    d=sub(M,ONE)
    m=sub(scale(a,3),sq(b))
    if m==ZERO:
        if mul(b,f)==(-3,0):
            for s in rows(M,W):
                yield rr[0],s
        return
    t=root(sub(mul(m,d),add(mul(a,sq(f)),scale(mul(b,f),2),(3,0))))
    if t is None:
        return
    for r in rr:
        g=cross((ONE,ONE,ONE),r)
        h=sub((-3,0),mul(b,f))
        j=add(mul(a,f),b)
        for l in sorted({t,neg(t)}):
            s=tuple(div(add(mul(e,l),mul(y,h),j),m) for e,y in zip(g,r))
            if all(map(integral,s)):
                s=tuple(map(ints,s))
                if any(r[i]==r[i-1] and pos(sub(s[i-1],s[i])) for i in (1,2)):
                    continue
                assert dot(r,s)==(-1,0) and dot(s,s)==d and add(*s)==f
                yield r,s


def planes(data,cnt):
    for L,S,rr,M,W in pairs(data,cnt):
        for r,s in extend(L,S,rr,M,W):
            cnt['planes']+=1
            a,b=norm(L),norm(M)
            if a%2==b%2==0:
                same=all(all(t%2==0 for t in sub(l,m)) for l,m in zip(r,s))
                if (a&-a)!=(b&-b) and not same:
                    continue
                if (a%16==4 and same and
                        add(div(S,L),div(W,M))!=add(div(ONE,conj(L)),div(ONE,conj(M)))):
                    continue
            cnt['dyadic']+=1
            yield L,r,M,s


def bez(a,b):
    """A gcd of a,b and two Bezout coefficients."""
    u,v=ONE,ZERO
    w,z=ZERO,ONE
    while b!=ZERO:
        q=tuple(map(round,div(a,b)))
        a,b=b,sub(a,mul(q,b))
        u,v=v,sub(u,mul(q,v))
        w,z=z,sub(w,mul(q,z))
    return a,u,w


def covector(V):
    g,a,b=bez(V[0],V[1])
    h,d,e=bez(g,V[2])
    assert abs(norm(h))==1
    w=tuple(ints(div(x,h)) for x in (mul(a,d),mul(b,d),e))
    assert dot(w,V)==ONE
    return w


def cube(x):
    return mul(x,sq(x))


def parameters(L,r,M,s,cnt):
    # x=p+V*w/R, w^2=c+c*z*w
    H0=sub(mul(L,M),add(L,M))
    V=primitive(cross(r,s))
    R=dot(V,V)
    c=div(mul(R,mul(L,M)),H0)
    a=div(R,c)
    p=tuple(div(neg(add(mul(M,i),mul(L,j))),H0) for i,j in zip(r,s))
    forms=[]
    for t,x in zip(p,V):
        g=mul(R,t)
        C=add(mul(g,t),div(sq(x),a))
        if not (integral(g) and integral(C)) or C==ZERO:
            return
        g,C=ints(g),ints(C)
        A=sub(scale(sq(t),2),div(C,R))
        B=div(mul(t,x),a)
        if B==ZERO and (not integral(A) or A==ZERO):
            return
        j=bez(bez(g,R)[0],sq(x))[0]
        assert norm(C)%norm(j)==0
        forms.append((A,B,abs(5*norm(C)**2//norm(j))))

    # The coefficient cz/R^2 modulo O from the relative cube.
    e=covector(V)
    pr=dot(e,p)
    G=neg(add(div(cube(dot(e,r)),L),div(cube(dot(e,s)),M),
              mul(a,cube(pr)),div(scale(pr,3),R)))
    g=mul(G,sq(R))
    if not integral(g):
        return
    g=ints(g)
    J=ints(div(mul(L,M),bez(L,M)[0]))
    if not integral(div(g,bez(sq(R),J)[0])):
        return
    d=lcm(*(v.denominator for v in c))
    if not integral(div(scale(g,d),bez(scale(sq(R),d),ints(scale(c,d)))[0])):
        return
    cnt['congruences']+=1
    return p,V,R,c,a,forms,G


def test(L,r,M,s,p,V,R,c,a,forms,G,z):
    if not integral(sub(div(mul(c,z),sq(R)),G)):
        return False
    T=mul(c,sq(z))
    if not integral(T):
        return False
    D=div(add((4,0),T),sq(a))
    if not integral(D) or not integral(div(D,conj(D))):
        return False
    D=ints(D)
    if norm(D)%2 or not (integral(div(D,sq(L))) and integral(div(D,sq(M)))):
        return False
    for i,j,(A,B,b) in zip(p,V,forms):
        X=add(A,mul(B,z))
        if not integral(X) or X==ZERO or b%norm(X):
            return False
        if not integral(add(scale(i,2),div(mul(j,z),a))):
            return False
        if not integral(div(mul(sq(N),D),X)):
            return False
        if not integral(div(mul(mul(N,D),mul(i,a)),X)):
            return False
    return True


def verify(data,cnt):
    axes=[]
    remaining=[]
    for tup in planes(data,cnt):
        par=parameters(*tup,cnt)
        if not par:
            continue
        forms=par[5]
        if not any(b!=ZERO for a,b,m in forms):
            axes.append(tup)
            continue
        pair=best(forms)
        assert pair is not None
        cnt['independent']+=1
        for z in sorted(set(independent(*pair))):
            cnt['parameters']+=1
            if test(*tup,*par,z):
                remaining.append(tup+(z,))
    return axes,remaining


def run():
    cnt=Counter()
    print('Both norms large, boxes',large())
    data=list(short(cnt))
    print('First length and second cutoff',max(x[0] for x in data),max(x[4] for x in data))
    axes,left=verify(data,cnt)
    print('Distinct fixed lengths',dict(cnt))
    assert (len(data),max(x[4] for x in data),cnt['dyadic'],cnt['independent'])==(614,4096,731,170)
    print('Fixed coordinate products',axes)
    print('Last relative norm test',left)
    assert sorted(axes)==[
        ((2,0),(neg(ONE),ZERO,ZERO),(3,0),(ONE,neg(ONE),ZERO)),
        ((2,0),(neg(ONE),ZERO,ZERO),(6,0),(ONE,ZERO,(2,0)))]
    assert left==[
        ((4,0),(neg(ONE),ONE,ONE),(12,0),(ONE,neg(ROOT),ROOT),ROOT)]


if __name__=='__main__':
    run()
