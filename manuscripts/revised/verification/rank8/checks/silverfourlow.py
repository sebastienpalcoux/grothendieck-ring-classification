"""Lower mass bound with four signed pairs in Q(sqrt2)."""
from fractions import Fraction as Q
from itertools import product
from math import gcd,lcm
from silverdata import B,C,T,M,codegree,f,indicators,moving,order,root,upper_inverse
from signedone import divs

t=Q(1,100000)
H=4*(3*t+root(7*t))
Y=1000


def one(t=t,H=H):
    for i,k,w,d in moving(500):
        for a,b,q,e,p,z in indicators(i,k):
            if (2*w+q-1)**2>H or q*q+(1-q)**2/3>1 or p+(1-q)**2/(1-w)>8:
                continue
            err=t+Q(4,Y)+root((t+Q(8,Y))*(8-p))
            if all(2*(z+sg*e)**2+max(Q(0),abs(1-w+sg*(1-q))-err)**2/2<Q(1,2)
                   for sg in (1,-1)):
                yield i,k,a,b


def two(t=t,H=H):
    for (i,a,w,d),(j,b,u,h) in product(moving(500),moving(Y)):
        if not order(codegree(i,a,2),codegree(j,b,2)):
            continue
        y=1-w-u
        if y<=Q(1,50) or y>=Q(71,100)+t:
            continue
        rep=(i,a)==(j,b)
        v=min(upper_inverse(j,b),2*(y.denominator*t)**2/(y-t))
        if d+h+max(0,y-t-2*v)**2>=Q(1,2):
            continue
        for A,D,q,e,p,z in indicators(i,a,rep or 0<y-w<=t):
            H1=H-(2*w+q-1)**2
            if H1<0:
                continue
            for X,V,x,r,c,s in indicators(j,b,rep or 0<y-u<=t):
                R=H1-(2*u+x-1)**2
                if R<0 or q*q+x*x+(1-q-x)**2/2>1:
                    continue
                g=1-q-x
                if p+c+g*g/y>8 or abs(2*y+g-1)>root(R)+H/4:
                    continue
                err=t+2*v+root((t+4*v)*(8-p-c))
                O=min((Q(1,2)-2*((z+sg*e)**2+(s+sg*r)**2)
                       -max(0,abs(y+sg*g)-err)**2)/2 for sg in (-1,1))
                if O>0:
                    yield (i,a,j,b),y,O,q-w,x-u,(A,D,X,V)


def masses():
    # Number d of ordinary sixes is 0 or 2. At least d further static
    # positions are multiples of three, each of codegree at least twelve.
    for d in (0,2):
        for w in (Q(0),Q(1,3),Q(1,4)):
            def extend(L,r,S):
                if not r:
                    if (0<S and Q(49,50)*S*S+w*w/2<Q(97,1000)
                        and sum(1 for g in L if g%3==0)>=d):
                        yield L,d,w,S
                    return
                for b in range(L[-1] if L else 8,41,2):
                    if S-Q(r,b)>Q(315,1000):
                        break
                    if S*b>1:
                        yield from extend(L+(b,),r-1,S-Q(1,b))
            yield from extend((),(4 if w else 6)-d,1-Q(d,6)-w)


def bounded(L,S):
    from silverdata import primitive
    for n in range(3,100):
        z=primitive(n)
        for s in S:
            kD,r0=divmod(C[n]*s.denominator,s.numerator)
            if r0 or kD%f.Hn[n]:
                continue
            for (i,a,h,b),y in L:
                N,R=y.numerator,y.denominator
                g0=lcm(a,b)
                for e in range(n):
                    if e>=9 and z and 2*g0*s.numerator%z:
                        continue
                    for l in divs(R*C[e]):
                        for j in range(1,n):
                            if e!=j and 2*g0*s.numerator%z:
                                continue
                            if e==j and e>=9:
                                continue
                            k,r=divmod(R*(C[e]+l*C[j]),N)
                            if r or k<100000*C[e] or k%lcm(g0,kD,l*f.H[j],f.Hn[e]):
                                continue
                            q=k//kD
                            if q*B[e]%B[n] or l*B[e]%B[j]:
                                continue
                            m=q*q*B[e]//B[n]
                            if m*m+1>=m*T[n-e] or pow(B[n]*kD,k.bit_length(),k):
                                continue
                            P=((e,k),(i,a),(h,b),(j,k//l))
                            if any(sum(M[z0]*(k//w)*T[z0]**v for z0,w in P)%k
                                   for v in (0,1,2,3)):
                                continue
                            yield n,q,P,s


def run():
    A=list(two())
    assert not list(one())
    L=set()
    for (i,a,h,b),y,O,x0,x1,_ in A:
        assert O<Q(97,1000) and y>=Q(5,12) and y.numerator<=15 and y.denominator<=28
        assert lcm(a,b)<=60 and lcm(a,b)%4==0
        assert abs(x1)>=Q(1,10) and abs(x0+x1)>=Q(1,10)
        assert (x0==0 and (i,a)==(1,6)) or abs(x0)>=Q(1,10)
        L.add(((i,a,h,b),y))
    S=set(z[-1] for z in masses())
    assert all(s.numerator<=109 and all(p<=13 for p in divs(s.denominator)
                                       if p>1 and len(divs(p))==2) for s in S)
    P=list(bounded(L,S))
    print("Eight, four signed pairs, small t. Values, spectra of two short pairs",len(A),len(L))
    print("  ordinary masses, surviving lists",len(S),len(P))
    assert not P


if __name__=="__main__":
    run()
