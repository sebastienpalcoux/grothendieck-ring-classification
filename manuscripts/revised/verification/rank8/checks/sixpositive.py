"""Scalar and column tests in twenty positive sextic fields."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt,lcm
from itertools import product
from sixirr import indices
from sixrat import factors,local,indicators,columns

fields = ((5,19),(5,31),(8,9),(8,13),(8,31),(12,7),(12,9),
          (13,7),(13,9),(17,7),(17,9),(21,9),(24,7),(24,9),
          (28,7),(29,7),(33,7),(33,9),(56,7),(77,7))
weights = ((1,0),(2,1),(1,1),(4,1),(3,1),(1,2),(1,10),
           (10,-1),(5,2),(3,2),(9,5),(39,20),(21,10))


def up(q):
    q = F(q)
    return F(isqrt(10**20*q.numerator//q.denominator)+1,10**10)


def cost(d,x,y,t):
    # t is twice the real part of the character at two.
    if d%2==0:
        return F(max(x*x,4*y*y),d)
    return max(F(x*x+t*x*y+y*y),F(x*x-2*t*x*y+4*y*y,4),F(y*y))/d


@lru_cache(None)
def tests(d,b):
    A = []
    u,v = (2 if d%8==1 else -2),(2 if b==31 else -1)
    for x,y in weights:
        h2 = cost(d,x,y,u)
        c = 2*up(cost(b,x,y,v))+2*up(cost(lcm(d,b),x,y,u*v//2))
        A.append((x,y,h2,c+F(1,10**10)))
    return A


def bounds(d,b):
    w0 = max((x+y-c-up(h2))/(x+2*y) for x,y,h2,c in tests(d,b) if y>=0)
    x,y,h2,c = tests(d,b)[1]
    assert w0>F(139,1000)
    assert x+y-c-up(4*h2/3)>F(48,100)
    return w0


def passes(d,b,s,Q,e=0,z=0):
    # e,z are the differences divided by sqrt(d).
    if s<F(2,3) or s+Q<F(5,4) or Q>1 or 2*s+Q<2 or Q<2*s-1:
        return False
    if s+Q<3*(s*s+3*((1-s)**2+d*e*e))-1:
        return False
    for x,y,h2,c in tests(d,b):
        if max(0,x*s+y*Q-c)**2+3*d*(x*e+y*z)**2>h2:
            return False
    return True


def irr(d,b,wmin=None,rmax=256):
    if wmin is None:
        wmin = bounds(d,b)
    for r,j,C,B in indices(d):
        if r>=rmax:
            continue
        for k in range(3*C,int(C/wmin)+1):
            n,m = B*k*k,B*k*C
            if n<36 or n%d or m%d or j*k%C:
                continue
            w,s = F(C,k),1-F(C,k)
            if w<wmin or 3*d*r>n:
                continue
            e = F(j*k//C,n)
            assert d*e*e==F(r,n)
            p,q = isqrt(8*m),isqrt(8*(m//d))
            for a,c in product(range(-p,p+1),range(-q,q+1)):
                if (a-d*c)%2 or (a-m)%2 or (c-m//d)%2:
                    continue
                T,z = (a*w+d*c*e)/2,(a*e+c*w)/2
                if n%2 and (T!=w or z!=(1 if d%8==1 else -1)*e):
                    continue
                if (1-T)**2/s+(a*T+d*c*z)/2>8:
                    continue
                if passes(d,b,s,1-T,e,z):
                    yield r,k,a,c


def equal(d,b,wmin=None):
    if wmin is None:
        wmin = bounds(d,b)
    for h in range(7,int(2/wmin)+1):
        s = 1-F(2,h)
        if 1-s<wmin:
            continue
        if any(l!=2 and i==1 and b%l for l,i in factors(h).items()):
            continue
        for a in range(5):
            if h%4 and a!=2:
                continue
            if h==8 and a%4:
                continue
            if h==8 and a==4:
                continue
            if h==12 and a==4:
                continue
            Q = 1-F(a,h)
            if passes(d,b,s,Q):
                yield h,a


def det(d,f,g):
    # Test that -fg is a local norm from the quadratic subfield.
    for l,k in factors(d).items():
        if l==2:
            e = factors(f*g).get(l,0)
            if d in (12,28) and f*g//2**e%4!=(1 if d==12 and e%2 else 3):
                return False
            continue
        x = d//l
        e = factors(f*g).get(l,0)
        y = f*g//l**e
        if pow(-y*(-x)**e,(l-1)//2,l)!=1:
            return False
    return True


def distinct(d,b,wmin=None,gmax=600):
    w0 = bounds(d,b) if wmin is None else wmin
    for f in range(7,int(2/w0)+1):
        if any(i==1 and b%l for l,i in factors(f).items()):
            continue
        if (d,b,f)==(28,7,7):
            x,y,h2,c = tests(d,b)[1]
            assert x+y-F(3,7)-F(2,600)-up(F(8,600))>c+up(h2)
        elif wmin is None:
            assert w0>F(1,f)+F(1,600)
        for g in range(f+1,gmax):
            w = F(1,f)+F(1,g)
            if w<w0:
                break
            if not local(d,b,f,g) or not det(d,f,g):
                continue
            s = 1-w
            for u,v in product(indicators(f),indicators(g)):
                A,B = F(u,f),F(v,g)
                Q = 1-A-B
                if Q*Q+6*(A*A+B*B)>1 or Q*Q/s+u*A+v*B>8:
                    continue
                if not (f%2 or g%2) and d%8!=1 and b!=31 and (f+g-2*(u-v))%8:
                    continue
                if not passes(d,b,s,Q) or s+Q<3*(s*s+F(6,f*f)+F(6,g*g))-1:
                    continue
                for r,l in columns(f,g,u,v):
                    if f==8:
                        p,q = f-6-r,f-6*u-l
                        if f*(f+2*p+q)<4*(6+p*p+r*r):
                            continue
                    yield f,g,u,v,r,l


def run():
    for d,b in fields:
        print("Positive sextic tests",d,b,list(irr(d,b)),list(equal(d,b)),list(distinct(d,b)))


if __name__=='__main__':
    run()
