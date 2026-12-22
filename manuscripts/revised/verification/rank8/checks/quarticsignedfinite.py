"""The finite signed dimensions with rational supplementary formal codegrees.

Exact mode and conductor tests, primitive d-number rays and the
integrality of traces against translated vacuum units.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, lcm, prod
from bisect import bisect_left, bisect_right
from quartic import conductors
from quartic_field import (
    ONE, Field, conjugate, fourier_num, galois_units, minus,
    pell_bounds, plus, quadratic_rays, relative_generator, rotate,
    scale, square_root
)
from quarticlow import divisors
from quartictracedual import evaluate, radical

R=10**10
B=10**11
LIMITS={5:880,8:560,12:280,24:180,28:180}


def sq(x):
    return x*x//R


def ceilroot(x):
    return isqrt(x*R)+1


def lower(d):
    return isqrt(d*R*R)


def proj(d):
    return isqrt(gcd(d,4)*R*R//d)+1


def ok(d,b,fixed=True):
    # b lower bound on two nontrivial conductors.
    V=isqrt(4*R*R//b)+1
    W=isqrt(2*R*R//b)+1
    for i in range(250,750,2):
        t=i*R//1000; T=t+R//500
        x=28*T//1000+1
        if t>proj(d)+2*x:break
        m=t-x
        if m<=V:return (i,0)
        y=(m-V)//2
        # v <= P Y sqrt(d) / b
        v=min(14*T//1000+1,(isqrt(313*d*R**4)//10+1)//(b*b*y)+1)
        L=R-4*V*V*m//(m*m-V*V)-1
        x=min(2*v,x)
        ratio=R
        if fixed and L>x:
            ratio=x*R//L+1
            x=min(x,v+v*x//L+1)
        if t>proj(d)+2*x:continue
        f=4*x+2*ceilroot(7*x)
        A=2*R*R//lower(d)+f+1
        P=2*W+4*v
        if ratio<R:
            y=(t-x-V)//2
            W0=min(W,V*(isqrt(625*R*R//(100*b))+1)*R//(y*(R-ratio))+v+1)
            P=2*W0+4*v
        coeff=lower(d)*(2 if d==5 else int(d%2==0))
        L=max(R-T,3*t-R,5*t+R*R//T-4*R,R//2)
        s=0
        for j in range(8):
            cap=A-coeff*sq(max(0,s-P))//R
            if cap<L:break
            w=(R-T)**2//(cap+3*R-5*t)
            if w>R//4:break
            s=max(s,R//2-ceilroot((cap-R//2)//6+1),R//2-ceilroot(R//4-w))
            if s>T:break
        else:return (i,v,x,A,s)


def cases(ds):
    for d in ds:
        if (d==ds[0] or ds[1]<ds[2]) and d*236**2<=gcd(d,4)*10**6:yield d
    if ds[1]==ds[2] and ds[1]<144 and ds[1]*236**2<=gcd(ds[1],4)*2*10**6:yield 0


def biquadratic_rays(K, leading, small, large, power=6):
    short = large
    tabs = []
    for i, d in enumerate(K.ds, 1):
        tab = {}
        for m, u, v, x in quadratic_rays(d, leading*large, large):
            b = [u, 0, 0, 0]
            b[i] = v
            tab.setdefault(m, []).append((*pell_bounds(x, v, large), tuple(b)))
        tabs.append(tab)

    for m in sorted(set(tabs[0]) & set(tabs[1]) & set(tabs[2])):
        for (i, I, a), (j, J, b) in product(tabs[0][m], tabs[1][m]):
            if max(i, j) > large**2*min(I, J):
                continue
            g3=gcd(a[1],b[2])
            if not g3:continue
            for k, H, c in tabs[2][m]:
                if max(k,j) > short**2 * min(J,H):
                    continue
                least_upper = min(I, J, H)
                if max(i, j, k) > large**2*least_upper:
                    continue
                if sorted((i, j, k))[1] > small**2*least_upper:
                    continue
                g1=gcd(b[2],c[3])
                g2=gcd(a[1],c[3])
                U=K.disc*g1*g2*g3
                if not U or max(i,j,k)>large*U**power:continue
                # a,b,c represent twice the B's, y represents 8mY.
                y = K.raw(a, K.raw(b, c))
                z = plus(y, scale(plus(a, plus(b, c)), 4*m))
                if K.raw(z, z) == scale(y, 4*z[0]):
                    yield K.primitive(z)


def cyclic_rays(K, leading, small, large):
    u = relative_generator(K.ds,K.alternate)
    lower = K.floor_quadratic(plus(u, conjugate(u)))-1
    assert lower >= 2
    bound = 0
    powers = {0: ONE}
    while lower**(bound+1) <= leading*large:
        bound += 1
        powers[bound] = K.mul(powers[bound-1], u)
        powers[-bound] = conjugate(powers[bound])

    short = large
    # Binary size of each positive real entry up to one.
    def dyadic(x):
        b = K.floor_quadratic(plus(x, conjugate(x))).bit_length()-1
        return b if K.sign(minus(x,ONE)) >= 0 else -b
    logs = {x:(dyadic(x),dyadic(rotate(x))) for x in powers.values()}

    tab = [(*pell_bounds(x, v, large), (u0, v, 0, 0))
           for _, u0, v, x in quadratic_rays(K.d, leading*large, large)]
    for a, h in product(powers.values(), repeat=2):
        i,j = logs[a]
        k,l = logs[h]
        if abs(j-k)>2+short.bit_length() or not -2<=i+l<=leading.bit_length()+2:
            continue
        r = K.mul(a, rotate(h))
        if r[0]>16*(K.diagonal[2]*gcd(r[2],r[3]))**16:continue
        if K.sign(minus(r, ONE)) < 0:
            continue
        t = plus(r, conjugate(r))
        i = K.floor_quadratic(t)
        j = K.floor_quadratic(rotate(t))
        if i > leading+1 or j > short+1:
            continue
        for lo, hi, b in tab:
            if (lo*(j-1) > large**3*(i+1) or (j>small+1 and lo*(j-1) > large*(i+1)*small**2) or
                    large*(i-1) > hi*(j+1)*small**2):
                continue
            x, y, _, _ = K.raw(b, plus(t, scale(ONE, 2)))
            root = square_root(x*x-K.d*y*y)
            if root is not None:
                z = K.raw(K.raw(b, plus(ONE, r)), (x+root, -y, 0, 0))
                yield K.primitive(z)


def vrays(K, leading, small, large):
    assert 1 <= small <= large <= leading
    enum = cyclic_rays if K.cyclic else biquadratic_rays
    yield from enum(K, leading, small, large)


def basic(K,R,C,S,c):
    D=radical(K,B)
    for w,n in vrays(K,R,S,C):
        c['rays']+=1
        if n>R*S*S*C:continue
        a=K.adjugate(w)
        if a[0]<4*n:continue # h>=4
        z=a[0]
        F=fourier_num(K,a)
        if any(d*v>32*gcd(d,4)*z*z for d,v in zip(K.ds,F)):continue
        c['mode']+=1
        r=tuple(evaluate(g,D)//(4*z) for g in K.orbit(a))
        u=r[0]
        if min(r[1:])<u-6 or min(r[1:])>14*B//1000+3:continue
        v,y,k=sorted(r[1:])
        if y*3*S<B*4-9*S:continue
        j=r.index(v,1)
        if K.cyclic and r[1]+6<k and j!=1 and r[1]>v+6:continue
        hmin=max(4,(z+3*n-1)//(3*n))
        if n*hmin**4>R*S*S*C:continue
        # At the large conjugates use exact Fourier tests later.
        c['shape']+=1
        U=galois_units(K,w,a,n)
        g=0
        for i,l in combinations_with_replacement(range(1,4),2):
            x=K.raw(K.orbit(a)[i],U[l])[0]//16
            g=gcd(g,x-z)
            if g and g<hmin*4*n:break
        if g<hmin*4*n:continue
        assert g%(4*n)==z%(4*n)==0
        if any(K.sign(minus(w,g))<0 for g in K.orbit(w)[1:]):continue
        if len(set(K.orbit(w)))<4:continue
        if any(K.sign(minus(scale(ONE,C),scale(g,hmin)))<0 for g in K.orbit(w)[1:]):continue
        if sum(K.sign(minus(scale(ONE,S),scale(g,hmin)))<0 for g in K.orbit(w)[1:])>1:continue
        c['real']+=1

        gg=gcd(*((i[0]-16)//4 for i in U))
        if gcd(gg,g//(4*n))<4:continue
        yield K.ds,K.alternate,w,n,z//(4*n),g//(4*n),gg,hmin,r


def allfields():
    for d,b,c in conductors(880):
        if not list(cases((d,b,c))):continue
        if b>=LIMITS.get(d,144):continue
        yield Field((d,b,c))
        if (d,b)==(40,80):yield Field((d,b,c),True)


@cache
def egypt(fs,G,s,n=4,m=4):
    if n==1:
        return [(G//s,)] if s>0 and G%s==0 and G//s in fs and G//s>=m else []
    if s<=0:return []
    l=max(m,G//s+1)
    H=n*G//s
    out=[]
    for d in fs[bisect_left(fs,l):bisect_right(fs,H)]:
        z=s-G//d
        for row in egypt(fs,G,z,n-1,d):
            out.append((d,)+row)
    return out


def forms(M,h,N):
    if M*N%h or N<4:return []
    return egypt(tuple(sorted(divisors(N))),N,N-M*N//h)


def quartic(records):
    for ds,alt,w,n,M,g,A,lo,r in records:
        K=Field(ds,alt)
        assert M*4*n==K.adjugate(w)[0]
        for v in range((g+4*M-1)//(4*M),g//lo+1):
            if g%v:continue
            h=g//v
            N=gcd(A,h)
            if h*3<=4*M or N<4 or M*N%h:continue
            if n*h**4%K.disc:continue
            f=fourier_num(K,K.adjugate(w))
            if any(d*x>32*gcd(d,4)*n*n*h*h for d,x in zip(ds,f)):continue
            yield (ds,alt),w,n,M,h,N,r


def quadr():
    for d in (5,8,12,13,17,24,28,40,44,56,60):
        for m,b,j,X in quadratic_rays(d,10**20,1):
            if X<35:continue
            assert 2*b%m==0
            M=2*b//m;V=X-2
            assert d*j*j==V*m
            assert d % m == 0
            # Enumerate divisors of 2V = (2d/m) j^2.
            vals=sorted({a*b*c for a in divisors(j) for b in divisors(j)
                         for c in divisors(2*d//m)})
            assert all(2*V%g==0 for g in vals)
            for g in divisors(M):
                low=4*g//3+1;high=4*g
                for den in vals[bisect_left(vals,low):bisect_right(vals,high)]:
                    if gcd(g,den)!=1:continue
                    h=M//g*den
                    N=gcd(h,2*V)
                    if (M*V)%h or N<4:continue
                    if M*M*V*d>gcd(d,4)*h*h*(V+4):continue
                    yield d,(b,j),m,M,h,N,X


def reciprocal_bounds(ds,w,n,M,h,N,r,fs):
    # t+Q and Q from the pair, with a strict upper bound for its mass.
    t=F(M,h)
    if isinstance(ds,int):
        x=t/r
        d=ds
        k=1
    else:
        fields,alternate=ds
        i=min(range(1,4),key=lambda j:r[j])
        d=fields[i-1]
        x=t*(r[0]+r[i]+7)/B
        k=2 if fields[1]==fields[2] and i!=1 else 1
    def up(x):
        return F(isqrt(int(x*B*B))+1,B)
    error=4*x+2*up(7*x)
    hi=min(up(F(4*k,d))+error-t,up(F(k*gcd(d,4),d))+error,1)
    lo=max(1-2*t,2*t-1,4*t+1/t-4,F(1,2)-t,
           2*(t*t+4*sum(F(1,f*f) for f in fs))-1)
    return lo,hi


def disc(ds,n,fs):
    u=prod(fs)
    def delete(x):
        for f in set(fs):
            if fs.count(f)>1:
                while gcd(f,x)>1:
                    x//=gcd(f,x)
        return x
    if isinstance(ds,int):
        options=(u,u*ds)
    else:
        options=(u*n*prod(ds[0]),)
    return any(isqrt(k)**2==k for k in map(delete,options))


def lists(source):
    c=Counter()
    out=[]
    for ds,w,n,M,h,N,r in source:
        c['scale']+=1
        for fs in forms(M,h,N):
            if all(i%2 for i in fs):continue
            c['length']+=1
            row=(ds,w,n,M,h,N,r,fs)
            lo,hi=reciprocal_bounds(*row)
            if hi<lo:continue
            c['cap']+=1
            if not disc(ds,n,fs):continue
            c['disc']+=1
            out.append((row,lo,hi))
    return out,tuple(c[k] for k in ('scale','length','cap','disc'))


@cache
def tables():
    c=Counter()
    fields=sorted(allfields(),key=lambda K:(K.ds[1],K.ds[0]))
    records=[]
    for K in fields:
        S=120 if K.ds[2]>=100 else 4000 if K.ds[2]>=24 else 100000
        records.extend(basic(K,10**304,2*10**20,S,c))
    return (len(fields),c,len(records)),lists(quartic(records)),lists(quadr())


def run():
    for d in (5,8,12,13,17,24,28,40,44,56,60):
        assert not ok(d,LIMITS.get(d,144))
    (n,c,r),a,b=tables()
    print('Signed quartic dimension, fields and rays',n,c['rays'],c['mode'],c['shape'],c['real'],r)
    print('Signed quartic dimension, scales through discriminant',a[1])
    print('Signed quadratic dimension, scales through discriminant',b[1])
    assert n==768

if __name__=='__main__':
    run()
