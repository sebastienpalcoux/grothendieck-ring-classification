"""Two fixed points. Descent from the positive component at g."""
from math import gcd, isqrt
from collections import Counter
import twosign as U
from twoeight import div, square


def fields():
    for c in range(5,1001):
        if U.fundamental(c):
            limit=250**2+2
            for y in range(1,1+limit//isqrt(c)):
                z=c*y*y+4
                if z>limit**2:
                    break
                if square(z):
                    yield c,isqrt(z)
                    break


def parameters(c):
    T,B,C,M=U.T,U.B,U.C,U.M
    for b,t in enumerate(T):
        if t>250**2+2:
            break
        if not b:
            continue
        for par in (0,1):
            x,y=B[par],B[(par+b)%2]
            step=y//gcd(x,y)
            for q in range(step,isqrt(249*y//x)+1,step):
                a=q*q*x//y
                d=a*(t-2)
                if d>=250**2 or d%c or a*a+1>=a*t:
                    continue
                for e in range(par,len(T)-b,2):
                    n=e+b
                    if C[e]>=32*250**8:
                        break
                    assert T[n]<10**58
                    if n<2 or 2*q*C[n]>=250*C[e]:
                        continue
                    if c*(T[n]-2)*q*q>=gcd(c,2)*B[n]*(250*C[e])**2:
                        continue
                    z=isqrt(d*(T[e]-2)//x)
                    assert z*z*x==d*(T[e]-2) and d%x==0
                    g=gcd(d//x,z,M[e])
                    if 32*g*g*d*d<=2*q*C[n]:
                        continue
                    yield n,e,q,d,g


def signed(c,counts):
    T,B,C,M=U.T,U.B,U.C,U.M
    for n,e,q,d,g in parameters(c):
        counts['indices']+=1
        for j in range(2 if c<13 else 1,n):
            if C[e]+2*g*C[j]<=q*C[n]:
                continue
            for r in div(2*g):
                if r*B[e]%B[j]:
                    continue
                A=C[e]+r*C[j]
                if A-U.cost(j,c)*r<q*C[n] or 2*A>=250*C[e]:
                    continue
                m=r*r*B[e]//B[j]
                assert m>1
                bound=gcd(8*d*d*(m-1)//B[e],2*g*(T[e]-T[j]),
                          2*(M[e]+r*M[j]),2*(T[e]*M[e]+r*T[j]*M[j]))
                if bound<=2*A:
                    continue
                counts['bounds']+=1
                assert bound<10**15
                for k in div(bound):
                    if k<=2*A or k>=250*C[e] or k%2 or k%q or k%r:
                        continue
                    if k%(k//2-A):
                        continue
                    h=k//(k//2-A)
                    if not square(2*h*B[e]*B[j]):
                        continue
                    if k%U.step[e] or k%(q*U.step[n]) or k%(r*U.step[j]):
                        continue
                    if pow((k//q)**2*B[n],15,k*k*B[e]):
                        continue
                    counts['mass']+=1
                    p=B[1]*k*k
                    O=U.loss(n,q)
                    H=U.loss(e,1)+U.loss(j,r)
                    if c*O>gcd(c,2)*p or c*H>gcd(c,4)*p or c*(2*O+H)>4*p:
                        continue
                    counts['energy']+=1
                    yield n,e,q,j,r,k,h


def columns(c,n,e,q,j,r,k,h):
    T,B,C,M=U.T,U.B,U.C,U.M
    a=q*q*B[e]//B[n]
    ds=a*(T[n-e]-2)
    u=isqrt(ds+4*a)
    assert u*u==ds+4*a
    S=q*C[n]
    l=k//h
    b=B[j]
    v=isqrt(b*(T[j]-2)//c)
    assert c*v*v==b*(T[j]-2)
    for y in range(1,(k//2-S)//l+1):
        x,i=divmod(k//2-S-l*y,r)
        if i or x<=0:
            continue
        # beta/P_j = (x+z sqrt(c)/B_j)/2
        bound=isqrt((b*b*x*x-1)//c)
        for z in range(-bound,bound+1):
            tr,o=divmod(b*b*C[j]*x+c*v*z,2*b)
            N,p=divmod(b*b*x*x-c*z*z,4*b)
            if o or p:
                continue
            # On each pair theta^2=tr(theta)*theta-N(theta).
            # Iteration gives exactly twice the projected unit
            # coefficients of L^2 and L^3, multiplied by k.
            E0,E1=C[e],S
            F0,F1=C[j],x
            for power in (2,3):
                E0,E1=E1,u*E1-a*E0
                F0,F1=F1,tr*F1-N*F0
                if 2*(E1+r*F1+l*y**power)%k:
                    break
            else:
                assert v*x+C[j]*z>0
                yield tr,N,u,a


def run():
    counts=Counter()
    for c,t in fields():
        counts['fields']+=1
        U.init(c,t)
        for p in signed(c,counts):
            n,e,q,j,r,k,h=p
            for b,N,u,a in columns(c,*p):
                counts['columns']+=1
                # b=Tr(beta), beta the larger conjugate. At the
                # smaller root of X^2-uX+a, evaluate X^2-bX+N.
                x,y=2*(N-a)+(u-b)*u,b-u
                z=u*u-4*a
                if (x,y)==(0,0):
                    counts['equal']+=1
                    continue
                if x<0 and (y<=0 or x*x>y*y*z) or y<0 and x>=0 and y*y*z>x*x:
                    counts['small']+=1
                    continue
                assert (c,n,e,q,j,r,k,h)==(12,4,0,1,3,6,120,3)
                assert (b,N,u,a)==(4,1,14,1)
                counts['conjugate']+=1
    print("Two fixed points, descent",dict(counts))
    assert counts['energy']==18 and counts['columns']==8


if __name__=="__main__":
    run()
