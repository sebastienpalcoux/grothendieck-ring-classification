"""Integral four-column profiles. Bounds use fractions throughout."""
from q_static import (F, K, bounds, mass, window, inverse_bound, upper_root, v)
from math import gcd, isqrt
from functools import cache
from itertools import product



def weight(w,x):
    return sum(i*j*j for i,j in zip(w,x))


def assignments(w,choices,n,s):
    if not w:
        if not s:
            yield ()
        return
    for x in choices[0]:
        if w[0]*x*x<=n:
            for a in assignments(w[1:],choices[1:],n-w[0]*x*x,s-w[0]*x):
                yield (x,)+a

@cache
def profiles(val,pattern):
    # Entries are constant on each orbit. pattern stores (degree,v_2(f)).
    w = tuple(g for g,e in pattern)
    B = [tuple(x for x in range(-3,4)
               if x%(4//gcd(4,1<<e))==0 and x%2==int(2*e==val))
         for g,e in pattern]
    Y = [(-1,0,1,2) if e>=2 else (0,) for g,e in pattern]
    result = []
    for b in assignments(w,B,14,2):
        l = b[0]
        bb = 2+weight(w,b)
        if bb>8+2*l:
            continue
        for a in (0,1):
            for y in assignments(w,Y,4-2*a,2-2*a):
                j = y[0]
                yy = 2*a+weight(w,y)
                for r in range(bb,17):
                    u = r-4*l
                    h = 2*r-4*l-8*j
                    o = 16-r-u-h
                    if min(u,h,o)<0:
                        continue
                    result.append((b,a,y,bb,yy,r,u,h,o))
    return result


def beta(fs,fac,C):
    """Guaranteed number of labels in the separate five-column calculation."""
    if fs.count(5)==2 and (2,5,5) in fac:
        if all(f==5 or d!=5 for g,d,f in fac):
            return 2
    if fs.count(5)==1 and C%5 and all(f==5 or f%5 for f in fs):
        return 1
    return 0


def dot_frozen(b,fac):
    return sum(F(x*g,f) for x,(g,d,f) in zip(b,fac))


def contains_zero(value,coefficient,width):
    if not width or not coefficient:
        return not value
    return 0 < -value/coefficient <= width


def group_cost(lines,weights,m):
    """Minimum of the weighted sum of the four group squares. If the
    induction pairing varies, lines[0] accepts an interval of targets."""
    t = [(F(w,r),h,z) for w,(r,h,z) in zip(weights,lines) if w and r]
    # Lists of the form (mass, slope, intercept). The first intercept can vary.
    def value(x):
        return sum(a*(h*x+z)**2 for a,h,z in t)
    if m is not None:
        return value(m)
    if not t:
        return F(0)
    return value(-sum(a*h*z for a,h,z in t)/sum(a*h*h for a,h,z in t))


def test(c,fs,fac,val,low,high,C=1,e=None):
    """Return (lower,upper,b,a,y) surviving exact inequalities.
    For a symbolic last denominator, width is the upper bound for 1/k."""
    s = mass(fs)
    width = F(0) if e is None else F(1,K)
    pat = tuple((g,v(f,2)) for g,d,f in fac)
    if width:
        pat += ((1,e),)
    L = beta(fs,fac,C)
    z = (s-width)**2/2+sum(F(1,f*f) for f in fs)
    for b,a,y,bb,yy,r,u,h,o in profiles(val,pat):
        l,j = b[0],y[0]
        if L and (r-bb<L or (yy==4 and a)):
            continue
        g = 2+j-l
        if g<0 or (g==0 and a!=1):
            continue
        lo = max(low, 2*(s-width)-1+F(L,5)+(F(1,g) if not a else 0))
        if lo>high:
            continue
        ci = a*s + dot_frozen(y,fac)
        if yy==4 and not contains_zero(ci-F(1,2),y[-1]-a,width):
            continue
        mi = s + dot_frozen(b,fac)
        lines = [(r-bb,1,-mi),(u,1,-1),(h,2,-1-2*a),(o,-4,2+2*a)]
        forced = {-F(k,t) for n,t,k in lines[1:] if not n}
        if len(forced)>1:
            continue
        m = next(iter(forced),None)
        if L==2 and r-bb==2 and m is not None:
            if not contains_zero(mi+s-F(1,5)-m,b[-1]-2,width):
                continue
        if bb==r:
            if m is not None and not contains_zero(mi-m,b[-1]-1,width):
                continue
            if not width:
                m = mi
        # With m forced, minimize independently at the endpoints of
        # the interval for mi or at zero distance. With m free discard
        # the variable term, except in the finite calculation.
        if width and r>bb and b[-1]!=1:
            if m is None:
                lines[0] = (0,1,0)
            else:
                delta = max(F(0),abs(m-mi)-abs(b[-1]-1)*width)
                lines[0] = (r-bb,1,delta-m)
        lo = max(lo,6*z+group_cost(lines,(6,2,0,2),m)-1-s,
                 2*z+group_cost(lines,(2,6,0,2),m)-1+s-width)
        hi = min(high,1-group_cost(lines,(0,0,4,2),m))
        if lo<=hi:
            yield lo,hi,b,a,y



def indicators(fac,a,width=0,e=None,short=None):
    """Dots of the indicator vector with orbit sums, with optional
    Cauchy relaxation of large rows or of a symbolic final entry."""
    real = 7-2*sum(1 for g,d,f in fac if d<0)
    def options(g,d,f):
        if f==4:
            return (2*a,)
        if f%2:
            return (g,)
        if short and f>short:
            return (None,)
        cap = isqrt(min(real*g*f,g*f*f//2))
        return range(-(cap//2*2),cap+1,2)
    for t in product(*(options(*o) for o in fac)):
        terms = [(x,g,f) for x,(g,d,f) in zip(t,fac)]
        norm = real-sum(F(x*x,g*f) for x,g,f in terms if x is not None)
        if norm<0:
            continue
        q = 1-sum(F(x,f) for x,g,f in terms if x is not None)
        undone = sum(F(g,f) for x,g,f in terms if x is None)
        if not undone and (not width or not e):
            yield q-width,q,t
        else:
            err = upper_root(norm*(width+undone))
            yield q-err,q+err,t


def targets(rec,tail=False,short=45):
    c,fs,fac,j = rec[:4]
    if tail:
        C,e,w = rec[4:]
        assert c in (5,8)

        lo,hi = window(c,fs)
        width = F(1,K)
        grid = [(w,lo,hi)]
    else:
        (starts,) = rec[4:]
        C,e,width = 1,None,0
        grid = []
        s = mass(fs)
        for w in sorted({h[2] for h in starts}):
            n = min(h[0] for h in starts if h[2]==w)
            p = inverse_bound(c,fs,n)
            grid.append((w,*bounds(c,fs,s,s,p)))
    for val,lo,hi in grid:
        if lo>hi:
            continue
        if fs[0]==4:
            trials = set(test(c,fs,fac,val,lo,hi,C,e))
        else:
            L = beta(fs,fac,C)
            lo = max(lo,2*(mass(fs)-width)-1+F(L,5))
            trials = {(lo,hi,(),0,())} if lo<=hi else set()
        for a in sorted({x[3] for x in trials}):
            for ql,qh,t in indicators(fac,a,width,e,short):
                if tail and c==5 and all(g==1 or f%2 for g,d,f in fac):
                    # Exact valuation-one pair when both are lines and
                    # the only potential partners have distinct degrees.
                    ax = [(x,f) for x,(g,d,f) in zip(t,fac) if g==1 and f%4==2]
                    if e==1 and len(ax)==1 and ax[0][1]<=10:
                        continue
                    if e!=1 and len(ax)==2 and all(x is not None for x,f in ax):
                        if sum(F(x-1,f) for x,f in ax):
                            continue
                for l,h,b,z,y in trials:
                    if a==z and l<=qh and ql<=h:
                        yield t,b,y,val
