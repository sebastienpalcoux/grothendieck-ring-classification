"""Cubic descent by two height estimates and dyadic pairing."""
from math import gcd, isqrt
from collections import Counter
from bisect import bisect_left, bisect_right
from cubic import Cubic, divisors
from cubictails import companion, logarithm, proj, scale
from integral import factors
from itertools import combinations

def pairs(K,Z,A,B,C,W,R,S,T,x,mu,small=None):
    # The same scale and character tests apply to the two height ranges.
    c=K.c
    P=A*A-3*B
    V=R*R-3*S
    n=A+x*R
    for M in divisors(mu):
        L=x*M
        if L>=40*A or not n<L<=2*n:
            continue
        if L%2 or L**3%(C*c*c) or M**3%(T*c*c) or x**3*T%C:
            continue
        if c*(P+x*x*V)>L*L:
            continue
        if L**2*(L-A)<5*C*c*c or M**3<4*c*c*T:
            continue
        if small:
            if M*S>=3*small*T:
                continue
            if T*small**3-M*S*small**2+M*M*R*small-M**3<=0:
                continue
        delta = K.p if C>1 else 1
        left=L-n
        for f in divisors(L//delta):
            if f<4 or f==5 or not L//f<left<=2*(L//f):
                continue
            q=left-L//f
            if L%q or q%delta:
                continue
            g=L//q
            if g==5 or (f%4==2)!=(g%4==2):
                continue
            a=x*C*T*f*g
            if f!=g or f%4==2:
                if isqrt(a)**2!=a:
                    continue
            if f==g==7 and isqrt(a)**2!=a and isqrt(7*a)**2!=7*a:
                continue
            yield Z,L,W,M,f,g

def small(c,bits=40):
    K=Cubic(c)
    height=768
    n=Counter()
    a=list(companion(K,1<<bits,bits+3))
    n["W"]=len(a)
    for Z,A,B,C,g,u in K.shapes(height,1<<(bits+3),True):
        n["Z"]+=1
        for x in divisors(g):
            if A>=x*(1<<(bits+3)):
                continue
            s,t,d=(i//x for i in u)
            for W,R,S,T,v in a:
                if (A+x*R)*S>=3*x*(1<<bits)*T:
                    continue
                mu=gcd(s+v[0],t+v[1],d+v[2])
                if x*mu<=A+x*R:
                    continue
                n["gcd"]+=1
                for row in pairs(K,Z,A,B,C,W,R,S,T,x,mu,1<<bits):
                    n["pair"]+=1
                    yield row
    print("small",c,n,flush=True)

def alphas(K,Z,L,W,M,f,g):
    c=K.c
    x=L//M
    A=K.tr(Z)
    B=K.tr(K.adjoint(Z))
    limit=1+3*A*L//B
    R=K.tr(W)
    ZW=A+x*R
    for v,r,_,_,_ in K.shapes(limit.bit_length(),1<<limit.bit_length()):
        for n in range(1,limit//r+1):
            u=scale(n,v)
            for j in range(3):
                u=K.sigma(u)
                p=K.mul(u,Z)
                U=K.tr(p)
                if U>=ZW or (ZW-U)**3<27*x**3*K.norm(W):
                    continue
                if c*proj(K,p)>L**2:
                    continue
                if U<=min(K.tr(K.mul(K.sigma(u),Z)),K.tr(K.mul(K.sigma(K.sigma(u)),Z))):
                    continue
                a=K.norm(p)
                if any(L*i%a for i in K.adjoint(p)) or L**3%(2*a*c*c) or L**2*(L-U)<5*a*c*c:
                    continue
                yield u,p

def both(K,Z,A,B,C,n,u,limit,large,targets):
    cap=min(limit,1+120*A*A//B)
    tab,keys=targets
    for x in divisors(u[0]):
        if A>=cap**6*(1+x**3*K.p**2//C):
            continue
        lo=A//(14*x) if large or A>=1<<86 else 0
        i0=bisect_left(keys,lo)
        i1=bisect_right(keys,39*A//x)
        n['tests']+=i1-i0
        a,b,d=(z//x for z in u[1])
        for i in range(i0,i1):
            W,R,S,T,r,v=tab[i]
            mu=gcd(a+v[0],b+v[1])
            if x*mu<=A+x*R:
                continue
            mu=gcd(mu,d+v[2])
            if x*mu<=A+x*R:
                continue
            n['gcd']+=1
            for row in pairs(K,Z,A,B,C,W,R,S,T,x,mu):
                n["pair"]+=1
                yield row


def middle(c,bits=32):
    K=Cubic(c)
    def targets(filt):
        a=sorted(filt,key=lambda e:e[1])
        return a,[i[1] for i in a]
    small=targets(K.shapes(157,1<<157,True))
    n=Counter()
    size=15*bits+1
    wide=targets(v for v in K.shapes(size,1<<size,True)
                 if v[1]**2<3072*v[2])
    n['W']=len(wide[0])
    # Restrict W only when the condition on the larger middle entry permits it.
    for Z,A,B,C,g,u in K.shapes(size,1<<size,True):
        if A*A>=3*B*(1<<bits):
            continue
        case=A<1<<151 and A*A<3072*B
        n['Z']+=1
        yield from both(K,Z,A,B,C,n,(g,u),(1<<bits),not case,
                        small if case else wide)
    print("middle",c,n,flush=True)



def primes(K):
    c=K.c
    qs={q for W,R,S,T,n in companion(K,1<<40,43)
        for q,e in factors(gcd(R,S)) if q%3==1 and q!=K.p}
    qs|={7:{61},9:{7},13:set(),19:{67}}[c]
    bad=[]
    for q in sorted(qs):
        a,b=[logarithm(K,q,z) for z in (K.U,K.V)]
        v=gcd(q**2,*(a[i]*b[j]-a[j]*b[i] for i,j in combinations(range(3),2)))
        assert v in (1,q)
        if v==q:
            bad.append(q)
    print("Descent primes",c,sorted(qs),bad)


def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))


def rotations(K,z):
    return z,K.sigma(z),K.sigma(K.sigma(z))


def length(K,v,w):
    n=8
    for u in v,w:
        z=K.sigma(u)
        a=K.tr(K.mul(K.adjoint(u),K.mul(z,z)))
        assert a%K.norm(u)==0
        n+=a//K.norm(u)
    assert n%28==0
    return n//28


def last(K,row,u,p):
    Z,L,W,M,f,g=row
    if L==784:
        assert K.c==7 and (f,g)==(4,4) and K.norm(W)==K.norm(Z)
        assert any(t%2 for t in u[1:]) and (L//M)**3%16!=15
        return
    assert Z==(1,2,1) and M==L
    if L==36:
        assert K.c==9 and (f,g)==(4,12)
        return
    assert L==28 and K.c==7 and W==(0,1,3) and (f,g) in [(4,28),(7,7)]
    if K.tr(p)==14:
        assert K.norm(W)==7
        return
    assert any(t%2 for t in p[1:])
    jobs=[]
    for w in rotations(K,W):
        total=plus(Z,w)
        if any(t%4 for t in total):
            continue
        for t in rotations(K,total):
            v=plus(t,scale(-1,p))
            if min(K.tr(v),K.tr(K.adjoint(v)),K.norm(v))<=0:
                continue
            assert length(K,Z,w)==12 and length(K,p,v)==8
            jobs.append((p,v))
    print("Descent at 28",p,jobs)


def run():
    for c in (7,9,13,19):
        K=Cubic(c)
        primes(K)
        a=set(small(c))
        b=set(middle(c))
        assert a==b and len(a)=={7:12,9:6,13:2,19:0}[c]
        n=0
        for row in sorted(a):
            for u,p in alphas(K,*row):
                n+=1
                print("Descent alpha",c,row,u,p)
                last(K,row,u,p)
        print("Descent totals",c,len(a),n)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
