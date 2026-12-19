"""The medium range of the dimension trace at eight."""
from fractions import Fraction as Q
from functools import cache
from math import lcm

from signedone import root
from silverdata import f, B,C, moving, upper_inverse, indicators
from silvertwotiny import fixed, square
from silvertwodirect import final

def inert(g,h,a,d):
    if g==h:return True
    for p in [3,5,11,13,19,29,37,43,53,59,61,67,83]:
        if (g%p==0 and (g//p)%p or h%p==0 and (h//p)%p) and ((g+h)%(p*p) or (a-d)%p):
            return False
    return True

@cache
def data(t):
    return [(g,h,a,d,x,z,p,R)for g,h,a,d,x,z,p,R in fixed(t,400) if z>0 and inert(g,h,a,d)
            and (g,h)!=(6,6) and (g,h)!=(5,5)]

def options(t,Y=20000):
    D=data(t)
    # k>100000. The index of I is at most five.
    for i,b,w,c0 in moving(Y,40):
        U=upper_inverse(i,b)
        if 2*w+root(8*w)+root(4*(3*t+root(7*t)))<1:continue
        for g,h,a,d,x,z,p,R in D:
            y=x-w
            if y<=Q(1,40) or y>Q(74,100) or 2*w+root(p*w)+root(R)<1:continue
            v=min(U,2*(y.denominator*t)**2/(y-t))
            if c0+max(0,y-t-2*v)**2>=Q(1,2) or x+z-t-4*U-root((t+8*U)*p)>1:
                continue
            rep=0<x-2*w<=t
            V=indicators(i,b,rep)
            if not V:continue
            Q0=root(R)
            for A,D0,q,e,c,u in V:
                if abs(q+2*w-1)>Q0 or p<c:continue
                s=R-(q+2*w-1)**2
                if s<0 or abs(z-q+2*y-1)>root(s)+3*t+root(7*t):continue
                if (z-q)**2>y*(p-c):continue
                err=t+2*v+root((t+4*v)*(p-c))
                O=min((Q(1,2)-2*(u+sg*e)**2-max(0,abs(y+sg*(z-q))-err)**2)/2
                      for sg in (-1,1))
                loss=sum(max(0,Q(1,h0)-Q(1,8)) for h0 in (g,h) if h0%2)
                if O<=Q(98,100)*(Q(1,4)-loss)**2 and not rep:continue
                yield (g,h,i,b),y,O
                break

def labels(H):
    for d,y in sorted(H.items()):
        g,h,i,b=d
        L=lcm(g,h,b)
        # allow both parities at repetitions
        par=None
        A=0<y-Q(C[i],b)<=Q(1,2000)
        if g!=h and not A:
            par=next(x for x in (0,1)if square(2*B[i]*B[x]*g*h))
        yield d,y.numerator,y.denominator,L,par,i


def spectra(A,low,tt):
    for (g,h,i,b),n,e,j,q,l,k in f.two_free(A,tt,51):
        if k<=100000 or k<low*C[e] or not final(n,e,q,k,i,b,j,l,g,h):
            continue
        yield ((e,k),(i,b),(j,k//l)),n,q,(g,h)


def run():
    from silvertwojoin import quick
    for low,tt in [(100000,1200000),(20000,100000),(2000,20000)]:
        H={d:y for d,y,O in options(Q(1,low))}
        A=list(labels(H))
        assert min(H.values())>Q(18,100)
        Z=list(spectra(A,low,tt))
        print("Eight, medium t. Divisor, labels, min y, max L, spectra",
              low,len(A),min(H.values()),max(r[3] for r in A),len(Z))
        if not Z:
            continue
        G=[(p,r)for p in Z for r in f.ordinary(*p)]
        V=[r for p,r in G if quick(p,r)]
        print("  ordinary and after moment tests",len(G),len(V))
        for W,ss in V:
            assert tuple(g for g in ss if g%5==0) in ((2310,),(480,))


if __name__=="__main__":
    run()
