"""Two supplementary signed pairs in discriminant five, small t."""
from fractions import Fraction as Q
from math import isqrt
from itertools import product
from signedone import root
from goldsignfour import B,C,T,f,opts,base,data

t0=Q(1,1200000)


def square(z):
    return isqrt(z)**2==z


def fixed(t,limit=52):
    H=4*(3*t+root(7*t))
    def values(g,h):
        if g%2:return (1,)
        k=min(isqrt(8*g),isqrt(g*g//2))
        A=range(-k,k+1) if g==h and g%5==0 else range(-2*(k//2),k+1,2)
        return [a for a in A if (2*(a+2)-g)**2*H.denominator<=2*g*g*H.numerator]
    for g in range(4,limit+1):
        for h in range(g,limit+1):
            if not square(g*h) and not square(5*g*h):
                continue
            x=1-Q(1,g)-Q(1,h)
            for a,b in product(values(g,h),values(h,g)):
                if g==h and (a<b or a!=b and (a%2 or b%2) and not g%2):
                    continue
                u,v=Q(a,g),Q(b,h)
                r=1-u-v
                p=8-a*u-b*v
                if r*r>p*x or 2*(u*u+v*v)+r*r/3>1:
                    continue
                R=H-2*((u+Q(2,g)-Q(1,2))**2+(v+Q(2,h)-Q(1,2))**2)
                if R>=0 and abs(2*x+r-2)<=root(2*R)+H/4:
                    yield g,h,a,b,x,r,p,R


def check(t=t0,Y=600,cap=52,lowerO=0):
    L=list(fixed(t,cap))
    H=4*(3*t+root(7*t))

    left=[]
    for r0 in L:
        g,h,a,b,x,r,p,R=r0
        if (x-t-Q(4,Y))**2>Q(2,5):continue
        if r-root((t+Q(8,Y))*p)>root(Q(2,5)):continue
        left.append(r0)
    assert not left
    for i,k in base(Y,25):
        w,d,u=data((i,k))
        if 2*w+root(8*w)+root(H)<1:continue
        for g,h,a,b,x,r,p,R in L:
            y=x-w
            if y<=0: continue
            assert y>t and not 0<x-2*w<=t
            v=min(u,2*(y.denominator*t)**2/(y-t))
            if d*d+5*max(0,y-t-2*v)**2>1 or 2*w+root(p*w)+root(R)<1:continue
            for q,e,c,iv in opts((i,k)):
                s=R-(q+2*w-1)**2
                if s<0 or p<c or abs(r-q+2*y-1)>root(s)+H/4:continue
                if (r-q)**2>y*(p-c):continue
                def cost(l):
                    err=l*(t+2*v)+root((t+4*v)*(p-c))
                    return (l+1)**2-(l*d+e)**2-5*max(0,abs(l*y+r-q)-err)**2
                if cost(0)<0:continue
                O=min(cost(1)/10,cost(2)/40,Q(1,5))
                if O>lowerO:
                    yield g,h,a,b,i,k,q,e,y,O


def ordinary():
    from itertools import combinations_with_replacement as reps
    for a in range(2):
        for gs in reps([g for g in range(24,97,6) if g%9],a):
            for h in range((4-3*a)//2+1):
                for rest in reps([8]+list(range(12,67,6)),4-3*a-2*h):
                    ar=tuple(sorted([6,6]*a+list(gs)+[6,12]*h+list(rest)))
                    s=Q(2,3)-sum(Q(1,i) for i in ar)
                    if s<Q(276,1000):
                        yield s


def run():
    L=list(check())
    print("Five, two supplementary pairs, tiny t. Static and short records",len(list(fixed(t0))),len(L))
    assert all(y.denominator<=72 and y>=Q(3,10) for g,h,a,b,i,k,q,e,y,o in L)
    L=[u for u in L if u[4:6]!=(1,2)]
    assert all((g,h)==(4,4) and a==b==0 or
               (i,k)==(1,3) and (g,h) in ((4,16),(4,20),(4,36),(8,8))
               for g,h,a,b,i,k,q,e,y,o in L)
    L=[u for u in L if u[:2]!=(4,4) or u[4]%3==0]
    assert all(y.denominator<=48 and y.numerator<=17 and k<=14 and
               (i==3 and o<Q(76,1000) or i==1 and o<Q(98,1000)) for g,h,a,b,i,k,q,e,y,o in L)
    print("  remaining pairs",sorted(set((g,h,i,k) for g,h,a,b,i,k,*_ in L)))
    S=set(ordinary())
    assert min(S)==Q(1,6) and max(s.numerator for s in S)==77
    from goldsignlow import primitive
    for n in range(24,40,3):
        assert all(s.numerator%primitive(n) for s in S)


if __name__=="__main__":
    run()
