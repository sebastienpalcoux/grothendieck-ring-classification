"""Descent in a free action of order two. Quadratic fields."""
from math import gcd, isqrt
from collections import Counter
from fractions import Fraction as Q
import twosign as U
from twoeight import div, square


def fields():
    for c in range(5,2001):
        if U.fundamental(c):
            limit=500**2+2
            for y in range(1,1+limit//isqrt(c)):
                z=c*y*y+4
                if z>limit**2:
                    break
                if square(z):
                    yield c,isqrt(z)
                    break


def parameters(c,L):
    T,B,C,M=U.T,U.B,U.C,U.M
    for b,t in enumerate(T):
        if t>(2*L)**2+2:
            break
        if not b:
            continue
        for par in (0,1):
            x,y=B[par],B[(par+b)%2]
            step=y//gcd(x,y)
            for q in range(step,isqrt((2*L-1)*y//x)+1,step):
                a=q*q*x//y
                d=a*(t-2)
                if d>=(2*L)**2 or d%c or a*a+1>=a*t:
                    continue
                for e in range(par,len(T)-b,2):
                    n=e+b
                    if C[e]>=4*(2*L)**8:
                        break
                    assert T[n]<10**101
                    if n<2 or q*C[n]>=L*C[e]:
                        continue
                    if c*(T[n]-2)*q*q>=4*gcd(c,2)*B[n]*(L*C[e])**2:
                        continue
                    z=isqrt(d*(T[e]-2)//x)
                    assert z*z*x==d*(T[e]-2) and d%x==0
                    g=gcd(d//x,z,M[e])
                    if 4*g*g*d*d<=q*C[n]:
                        continue
                    yield n,e,q,d,g


def signed(c,counts):
    T,B,C,M=U.T,U.B,U.C,U.M
    L=100000 if c in (8,12) else 250
    for n,e,q,d,g in parameters(c,L):
        counts['indices']+=1
        for j in range(2 if c<13 else 1,n):
            if B[e]!=B[j] or C[e]+g*C[j]<=q*C[n]:
                continue
            for r in div(gcd(C[e],g,q*C[n])):
                k=C[e]+r*C[j]
                if k<=q*C[n] or k>=L*C[e] or k%q:
                    continue
                if k-q*C[n]<r*U.cost(j,c):
                    continue
                assert r>1
                counts['scales']+=1
                if k%U.step[e] or k%(q*U.step[n]) or k%(r*U.step[j]):
                    continue
                counts['different']+=1
                if (4*d*d*(r*r-1))%(k*B[e]) or (g*(T[e]-T[j]))%k:
                    continue
                counts['determinant']+=1
                assert (c,n,e,j,q,r,k)==(5,10,6,8,2,6,300)
                if (M[e]+r*M[j])%k or (T[e]*M[e]+r*T[j]*M[j])%k:
                    continue
                yield c,n,e,q,j,r,k


def static():
    # Necessary tests on two rational codegrees in the very small tail.
    U.init(8,6)
    for f in range(3,7):
        for g in range(f,26):
            s=1-Q(1,f)-Q(1,g)
            if s>Q(709,1000) or f==3<g and abs(s-Q(1,2))>=Q(53,1000):
                continue
            for a in range(2,11):
                if f!=g and not square(8*U.B[a]*f*g):
                    continue
                D=s*U.C[a]
                if D>=2 and 0<D%2<s*Q(1000,2414)**a:
                    yield f,g,a


def run():
    assert not list(static())
    counts=Counter()
    rows=[]
    for c,t in fields():
        counts['fields']+=1
        U.init(c,t,10**102)
        rows.extend(signed(c,counts))
    print("Free quadratic descent",dict(counts),rows)
    assert not rows and counts['determinant']==1


if __name__=='__main__':
    run()
