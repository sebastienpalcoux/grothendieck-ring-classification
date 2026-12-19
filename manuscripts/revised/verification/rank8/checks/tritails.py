"""The two fixed points, upper bounds on rational codegrees."""
from fractions import Fraction as Q
from math import isqrt, lcm
from functools import cache
from itertools import product
from twoforms import positive
from twoextra import modes, square
from tworanges import root


@cache
def short(f,cap):
    # Rational shared row. cap bounds the inserted indicator norm.
    if f<5 or f%8 not in (0,4,5,7):
        return ()
    if not any(square(f-4-2*u*u) for u in range(1+isqrt((f-4)//2))):
        return ()
    if f%2:
        return (1,)
    n=isqrt(cap*(f-4))
    return tuple(range(-n+(n+f//2-2)%4,n+1,4))


@cache
def val(l,cap):
    n=isqrt(l*cap)
    return tuple(range(-n+(n+l//2-2)%4,n+1,4))


def column(f,l,x,commuting=False):
    # Compression to M, lambda and I. The perturbation at M
    # majorizes the errors for all four positive forms.
    sc=lcm(63 if commuting else 39,30,2,f,l)
    def clear(rows):
        out=[[sc*q for q in row] for row in rows]
        assert all(x%1==0 for row in out for x in row)
        return [[int(t) for t in row] for row in out]
    p=Q(1,39)
    if not commuting:P=clear([[20*p,12*p,10*p],[12*p,15*p,6*p],[10*p,6*p,5*p]])
    if commuting:
        p=Q(1,63)
        P=clear([[32*p,18*p,16*p],[18*p,18*p,9*p],[16*p,9*p,8*p]])
    D=clear([[2,0,0],[0,1,0],[0,0,1]])
    s=Q(1,2)-Q(1,f)-Q(1,l)
    q=1-Q(1,f)-Q(x,l)
    for a in range(1-f,f):
        for r in range(1-f,f):
            if l*r%f:
                continue
            if 2+a*a+r*r+(f-2-a-r)**2>f+(f-1)*a:
                continue
            for h in range(-l//2,l+1):
                if 2*(h*h+2)>l*l+l*h:
                    continue
                S=clear([[2*s,Q(2,f),Q(2,l)],
                         [Q(2,f),Q(a,f),Q(r,f)],
                         [Q(2,l),Q(r,f),Q(h,l)]])
                for t in range(-l,l+1,2):
                    if t*t+2*x*x>l*l:
                        continue
                    V=clear([[2*q,Q(2,f),Q(2*x,l)],
                             [Q(2,f),Q(a,f),Q(r,f)],
                             [Q(2*x,l),Q(r,f),Q(t,l)]])
                    for m,n,z in ((1,-1,0),(1,1,-2),(1,1,2),(3,1,8)):
                        B=[[m*D[i][j]+n*V[i][j]+z*S[i][j]-
                            (m+n+z)*P[i][j] for j in range(3)] for i in range(3)]
                        B[0][0]+=sc//30
                        if not positive(B):
                            break
                    else:
                        yield a,r,h,t


def tails():
    H=30000
    p=Q(16,H*H)
    E=2*root(8*p)
    for c in (5,8,13,17):
        r=root(Q(1,c))
        for f in range(5,200):
            if not short(f,3):
                continue
            for l in range(6,200,2):
                if l%4 and l%12!=6:
                    continue
                six=l%4==2
                s0=Q(1,2)-Q(1,f)-Q(1,l)
                s=s0-Q(1,H)
                if s>r+2*p:
                    continue
                high=min(j*r-a*s+2*a*p+E for a,j in modes(c) if a>=0)
                if 1-root(8*(Q(1,2)-s))>high:
                    continue
                L=s*s+Q(2,f*f)+Q(2,l*l)+Q(3,16)+(Q(1,4)-Q(1,f))**2+Q(six,144)
                low=max(3*L-Q(7,8)-s0,
                        -2+4*s+2*(Q(3,4)-s0)**2/(Q(7,8)-L),Q(5,26)-2*s0)
                if low>high:
                    continue
                for R in (6,8):
                    for b in short(f,1 if R==8 or six else 3):
                        for d in ((-2,0,2) if R==6 and six else (0,)):
                            sets=(1+l//6*(1-d),) if six else val(l,R)
                            for x in sets:
                                j=R-Q(b*b,f)-Q(x*x,l)
                                if j<0:
                                    continue
                                q=1-Q(b,f)-Q(x,l)
                                e=root(j/H)
                                if q-e>high or q+e<low:
                                    continue
                                q2=max(0,abs(q)-e)**2
                                if q2>j*s0 or q2+Q(3*b*b,f*f)+Q(2*x*x,l*l)+Q(d*d,9)>1:
                                    continue
                                yield c,f,l,b,x,d


def run():
    cases=sorted(set(tails()))
    print("Two fixed points, large missed codegree",cases)
    tests=set()
    for c,f,l,b,x,d in cases:
        if f==8:
            assert (c,l,b,x,d)==(5,6,2,2,0)
        else:
            assert f in (5,7) and b==1 and l%4==0
            tests.add((f,l,x))
    for f,l,x in sorted(tests):
        assert not list(column(f,l,x))
    print("Large missed codegree, odd shared row: all compressions excluded")


if __name__=="__main__":
    run()
