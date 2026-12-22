"""The scale bound for four signed pairs at discriminant eight."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import gcd,lcm

from silverdata import (f,T,B,C,M,indicators,codegree,order,upper_inverse,
                        moving,root,primitive)

eta=Q(1,2500000)
Y=2000000
half=Q(1,2)


@lru_cache(None)
def rows(i,b,rep):
    w=Q(C[i],b)
    return [(a,d,q,e,8-p,v) for a,d,q,e,p,v in indicators(i,b,rep)
            if abs(q)<1 and 3*q*q+(1-q)**2<=3 and p+(1-q)**2/(1-w)<=8]


@lru_cache(20000)
def large(i,b,rep,r):
    # H and J are at least r. Keep the possibilities at I.
    out=[]
    w=Q(C[i],b)
    x=eta+Q(2,r)
    for a,d,q,e,p,v in rows(i,b,rep):
        err=2*x+2*root(p*x)
        if all(2*(v+sg*e)**2+max(Q(0),abs(1-w+sg*(1-q))-err)**2/3<half
               for sg in (1,-1)):
            out.append((a,d,q,e,p,v))
    return out


def preliminary():
    for i,b,w,d in moving(320):
        if d+Q(95,100)*(1-w-Q(1,100))**2-Q(4,682)<half:
            # w_H<=1/100 would give H,J>682.
            for a,y,q,e,p,v in rows(i,b,False):
                L=eta+Q(1,682)
                assert 2*(v+e)**2+max(Q(0),2-w-q-Q(1,100)-2*L-
                                             root(p*(Q(1,100)+4*L)))**2/2>=half
        # For H>2000 we must have t>1/200.
        t=Q(1,200)
        for a,y,q,e,p,v in rows(i,b,False):
            assert 2*(v+e)**2+max(Q(0),2-w-q-t-Q(4,2000)-root(p*(t+Q(8,2000))))**2/2>=half
        for a,y,q,e,p,v in large(i,b,False,Y):
            yield i,b,a,y


def shortlisted():
    # The short members I,H. Group H by a lower bound for the preliminary test.
    L=[]
    for h,c,x,d in moving(Y,100):
        V=upper_inverse(h,c)
        r=next(b for b in (500000,100000,10000,5000,2000,1000,500,200,100,50,20,1) if b*V<=1)
        L.append((h,c,x,d,V,r,codegree(h,c,2)))
    for i,b,w,d in moving(320):
        I=codegree(i,b,2)
        for h,c,x,g,z,r,F in L:
            if not order(I,F):
                continue
            rep=(i,b)==(h,c)
            options=large(i,b,rep,r)
            if not options:
                continue
            y=1-w-x
            if not Q(1,2000)<y<Q(86,100) or d+g+Q(95,100)*y*y-4*y*z>=half:
                continue
            L0=z+eta
            for a,y0,q,e,p,v in options:
                err=2*(L0+z)+2*root(p*(L0+z))
                if any(2*(v+sg*e)**2+max(Q(0),abs(1-w+sg*(1-q))-err)**2/3>=half
                       for sg in (1,-1)):
                    continue
                U=half-2*(v+e)**2
                if 2-w-q-x>root(2*U)+2*L0+root(p*(x+4*L0)):
                    continue
                if 2-w-q-y>root(U)+2*z+root(p*(y+4*z)):
                    continue
                yield ((i,b,h,c),y.numerator,y.denominator,lcm(b,c),None,max(i,h))
                break


def equal(L):
    # Equal norms E,J. Then y=t+w_J<=.588s and J>100000.
    for (i,b,h,c),N,R,*_ in L:
        y=Q(N,R)
        w,x=Q(C[i],b),Q(C[h],c)
        if y>Q(297,1000):
            continue
        O=Q(578,100)*y*y
        if O+Q(T[i]-2,B[i]*b*b)+Q(T[h]-2,B[h]*c*c)+y*y/2-Q(2,100000)>half:
            continue
        v0=upper_inverse(h,c)
        if f.big(h,c,10000):
            p=Q(1,10000)+Q(1,100000)+eta
            for a,d,q,e,bud,v in rows(i,b,False):
                err=2*p+2*root(p*bud)
                if all(2*(v+sg*e)**2+max(Q(0),abs(1-w+sg*(1-q))-err)**2/3+O<=half
                       for sg in (1,-1)):
                    yield i,b,h,c
        else:
            rep=(i,b)==(h,c)
            p=eta+Q(1,100000)
            for A,D in product(rows(i,b,rep),rows(h,c,rep)):
                a,d,q,e,bud,v=A
                a1,d1,t,e1,bud1,v1=D
                z=1-q-t
                cost=bud+bud1-8
                if z*z>cost*y or q*q+t*t+z*z/2>1:
                    continue
                err=2*p+2*root(p*cost)
                if all(2*((v+sg*e)**2+(v1+sg*e1)**2)+O+
                       max(Q(0),abs(y+sg*z)-err)**2/2<=half for sg in (1,-1)):
                    yield i,b,h,c


def spectra(L,tt):
    for (i,b,h,c),n,e,j,q,l,k in f.two_free(L,tt,51):
        if k<=100000 or max(i,j,h)==1 or (k//l)%f.H0[j]:
            continue
        P=((e,k),(i,b),(h,c),(j,k//l))
        if any((k//w)*B[e]%B[a] for a,w in P):
            continue
        if any(sum((k//w)*M[a]*T[a]**u for a,w in P)%k for u in (0,1,2,3)):
            continue
        if 16*q*q*(T[n]-2)//B[n]+sum(8*(k//w)**2*(T[a]-2)//B[a] for a,w in P)>4*k*k:
            continue
        yield P,n,q


def masses():
    def step(L,S):
        if len(L)==6:
            if 0<S<Q(134,1000):
                yield S
            return
        for g in range(L[-1] if L else 4,251,2):
            if (g==4 and L.count(4)>=2) or (g==6 and (L.count(4)==2 or L.count(6)>=2)):
                continue
            if S-Q(6-len(L),g)>=Q(134,1000):
                break
            if S*g>1:
                yield from step(L+(g,),S-Q(1,g))
    yield from step((),Q(1))


def dimensions(A):
    for n in range(7,100):
        z=primitive(n)
        for s in A:
            if z//gcd(z,s.numerator)>=200:
                continue
            D,r=divmod(C[n]*s.denominator,s.numerator)
            if r or D%f.Hn[n]:
                continue
            for e in range(6,n):
                for q in range(1,(200*C[e]-1)//D+1):
                    k=D*q
                    if k<=100000 or k%12 or q*B[e]%B[n] or pow(B[n]*D,k.bit_length(),k):
                        continue
                    a=q*q*B[e]//B[n]
                    if a*a+1>=a*T[n-e]:
                        break
                    if gcd(k,pow(z,k.bit_length(),k))*C[e]>=k:
                        continue
                    yield n,s,e,q,k


def join(p):
    n,s,e,q,k=p
    slots={(w,m%k) for i,b,w,m,v in f.slots(k,e,n) if f.big(i,b,Y)}
    return any((k*5//6-C[e]-w,(-M[e]-k//12*M[1]-m)%k) in slots for w,m in slots)


def run():
    R=list(preliminary())
    print("Eight, four pairs, k above 100000. Large H, rows",R)
    assert R==[(1,12,8,4),(1,16,10,4)]
    A=set(masses())
    V=list(dimensions(A))
    print("  ordinary masses, largest numerator, scales",len(A),max(s.numerator for s in A),len(V))
    assert not any(join(p) for p in V)
    L=list(shortlisted())
    print("  short H, lists, maximum lcm",len(L),max(r[3] for r in L))
    assert not list(equal(L))
    for tt in (2000,200):
        J=[r for r in L if f.big(r[0][2],r[0][3],2000)==(tt==200)]
        S=list(spectra(J,tt))
        print("  t above 1/"+str(tt)+", lists and signed spectra",len(J),len(S))
        assert not any(list(f.ordinary(*p)) for p in S)


if __name__=="__main__":
    run()
