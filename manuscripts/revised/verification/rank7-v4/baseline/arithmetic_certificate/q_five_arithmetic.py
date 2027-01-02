"""Finite and symbolic static spectra with at most one four (after repetitions).

Use q_five_frames.py for the complete calculation through the terminals.
The last denominator k in symbolic() ranges from K to infinity.
"""
from q_static import (K, F, factors, fundamental, square_class, trace, v, period,
                      starts, symbol, local_matching, unit, bounds, mass, pf, window)
from math import gcd, isqrt, lcm


def prefix(c,fs=()):
    left=5-len(fs)
    if left==1:
        yield fs
        return
    a,b=mass(fs).as_integer_ratio()
    low=4 if not fs else max(fs[-1],5)
    hi=600
    if fs==(4,5,5):hi=200
    if not fs:hi=10
    for f in range(low,hi):
        if a*f>b*left and c*(a*f-b*left)**2>b*b*(f*f+4*c):break
        if f==5 and fs.count(5)==2 or fs.count(f)==3:continue
        if 5 in fs and f%25==0:continue
        yield from prefix(c,fs+(f,))


def goodprefix(c,fs):
    """Prefix thinning valid also when the final codegree is repeated."""
    h=fs[-1]
    s0=mass(fs)
    s=s0-F(1,h)
    if s<=0:return True
    L=lcm(*fs)
    if s*s>F(1,c)+F(4,L*L):return False
    if L*L*s*s>2:
        lo,hi=bounds(c,fs,s,s0,1/(L*L*s-2/s))
        if fs.count(5)==2 and symbol(c,5)!=1 and not any(f!=5 and f%5==0 for f in fs):
            # No additional pair over Q(sqrt(5)), including when h=k.
            lo=max(lo,2*s-F(3,5))
        if lo>hi:
            return False
    return True


def rows(c,fs):
    a,b=mass(fs).as_integer_ratio()
    last=fs[-1]
    if fs.count(last)<3:yield fs+(last,)
    classes={square_class(c,fs,fac,j) for fac in factors(fs,c) for j in (0,1)}
    for C in sorted(classes):
        for w in range(isqrt(last//C)+1,isqrt((K-1)//C)+1):
            k=C*w*w
            if c*(a*k-b)**2 > b*b*(k*k+4*c):break
            yield fs+(k,)

def records(c,fs):
    if fs==(4,5,5,6,6):return
    L=lcm(*fs)
    A=L-sum(L//x for x in fs)
    g=gcd(L,A)
    if A<=0 or c*A*A>L*L+4*c or g & (g-1):
        return
    s=F(A,L)
    for fac in factors(fs,c):
        par=[j for j in (0,1) if square_class(c,fs,fac,j)==1]
        if not par:continue
        if not all(local_matching(c,fac,p,s) for p in pf(L)):continue
        for j in par:
            st=starts(c,fs,j)
            if st:yield c,fs,fac,j,st


def finite():
    """Records include the full union of height progressions."""
    for c in range(5,780):
        if not fundamental(c):continue
        for fs in prefix(c):
            if not goodprefix(c,fs):continue
            for gs in rows(c,fs):yield from records(c,gs)



def tail(c,fs,fac,j,C,p):
    """At odd p only existence matters. At two return e and v2(N(D))."""
    b=max(v(f,p) for f in fs)
    T=unit(c)
    t=trace(T,3 if T%2 else 1)
    if p==2:
        db=((v(t+2,2),v(t-2,2)),) if j else ((2*v(t,2),v(t*t-4,2)),(2,None))
        cap=max(a//2 for a,_ in db)
    else:cap=0
    for e in range(v(C,p),max(2,b)+3,2):
        # Beyond max(2,b) keep the first representative of each parity.
        if 5 in fs and p==5 and e>=2:continue
        if p!=2 and j and period(T,p,max(b,e))[1]%2==0:continue
        if p==2:
            reps=range(1,2**(1+cap),8)
        else:
            reps={x*x%p for x in range(1,p)} if e in (b,1) else (1,)
        for z in reps:
            k=C*p**(e-v(C,p))*z
            s=mass(fs+(k,))
            if not s:continue
            a=max(e,b)+v(s.numerator,p)-v(s.denominator,p)
            if a>cap:continue
            if not local_matching(c,fac+((1,1,k),),p,s):continue
            if p!=2:
                yield e
                return
            for w,minus in db:
                if w<2*a or minus is not None and max(e,b)>minus:continue
                if w+2*(max(e,b)-a)<v(c,2):continue
                yield e,w+2*(max(e,b)-a)

def symbolic():
    """Keep c, the four codegrees, their orbits, index parity, C, e, v2(N)."""
    for c in range(5,30):
        if not fundamental(c):continue
        for fs in prefix(c):
            h=fs[-1]
            if (mass(fs)-F(1,K))**2>F(1,c)+F(4,K*K):continue
            lo,hi=window(c,fs)
            if lo>hi:continue
            for fac in factors(fs,c):
                for j in (0,1):
                    C=square_class(c,fs,fac,j)
                    if not all(next(tail(c,fs,fac,j,C,p),None) is not None
                                     for p in pf(lcm(*fs)*C) if p!=2):continue
                    for e,val in sorted(set(tail(c,fs,fac,j,C,2))):
                        yield c,fs,fac,j,C,e,val
