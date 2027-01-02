"""Separate verification of the degree-six Fourier bounds and finite sieve.
Use exact pairs 2 Re, 2 Im/sqrt(3), every subset of six places, and
outward dyadic enclosures on a 2^-60 grid. Redo the terminal bounds for
every coefficient in the proof. All algebraic comparisons are rational.
"""
from fractions import Fraction as Q
from itertools import product,combinations
from math import isqrt,prod,lcm,gcd
from functools import cache
if not __debug__:raise RuntimeError("Assertions required")
B=1<<60
def floor(x):
    return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def cdiv(x,y):return -(-x//y)
def ru(n):
    # ceil(B sqrt(n))
    assert n>=0
    a=floor(n*B*B)
    m=isqrt(a)
    return m+(m*m<n*B*B)
def up(x):return Q(ru(x),B)
def ang(k):return ((2,1,-1,-2,-1,1)[k%6],(0,1,1,0,-1,-1)[k%6])
def norm(terms):
    x=y=0
    for a,k in terms:
        i,j=ang(k)
        x+=i*a
        y+=j*a
    return Q(x*x+3*y*y,4)
@cache
def muls():
    # Contributions from all nontrivial modes in both orientations.
    return [list({tuple(ru(norm((1,i*k) for i in X)) for k in (1,2,3))
                    for X in combinations(range(6),j)}) for j in range(1,7)]
def hull(x,l,z):
    # Magnitudes already incorporate 1/sqrt(d) and the fixed point scale.
    s=z-l
    if s<=0 or x>=2*s:return x+l
    return z+cdiv(x*x,4*s)
@cache
def cost(d,h,typ,A=0,P=0,C=0,J=0,R=0,Y=0,moving=False):
    if typ in ('p','q','pos'):
        n=1 if d%2==1 else dict(p=2,q=4,pos=1)[typ]
        return ru(Q(n,d))
    if typ=='pair':
        if d%2==0:return ru(Q(max(A*A,4*C*C),d))
        return ru(Q(max(norm(((u,0),(C,h))) for u in [A,-Q(A,2),0]),d))
    assert typ=='joint'
    p=norm([(A,0),(-int(moving),J)])
    q=[(P,0),(R,J)]
    w=[(C,h),(Y,h+J)]
    if d%2==0:
        return hull(ru(Q(2*p,d)),0,ru(Q(4*max(norm(q),norm(w)),d)))
    l=norm(q+w)
    z=max(norm(q+[(x,k+3) for x,k in w]),norm(w))
    return hull(*(ru(Q(n,d)) for n in (p,l,z)))

@cache
def widths(m,typ,*args):
    X,Y,Z=(cost(*t,typ,*args) for t in m)
    return (0,)+tuple(max(cdiv(2*x*X+2*y*Y+z*Z,B) for x,y,z in choices) for choices in muls())
@cache
def endpoints(m,g,Q0,N,pure=False,steps=6):
    t=Q(g-1,g)
    a=2 if pure else 1
    b=a+1
    b1=widths(m,'pos' if pure else 'q')
    b2=widths(m,'pair',2,0,1) if pure else widths(m,'joint',0,1,1)
    u=[0]
    for k in range(1,7):
        v=(k*(a*t+Q0)-Q(b2[k],B))/6
        w=(b*v+3-up(9+6*b*v))/(b*b) if v>0 else Q(0)
        u.append(max(0,floor(w*B),floor((k*t*B-b1[k])/6)))
    h=cdiv(B,g)
    for step in range(steps):
        S=0
        L=[]
        for j in range(1,6):
            new=max(S,u[j+1]-h,j*u[j+1]//(j+1))
            L.append(new-S)
            S=new
        L.sort()
        if L[0]==0:break
        target=cdiv(B**6,N*prod(L))
        if target>=h:break
        h=target
    return Q(h,B),[Q(x,B) for x in L],Q(u[1],B)
def keep(m,f,g,Q0,N,pure=False,coarse=False,limit=256):
    h,L,lo=endpoints(m,g,Q0,N,pure,1 if coarse else 6)
    s,t=Q(f-1,f),Q(g-1,g)
    if h<lo:return False
    if pure:return all(A*s+Q0-Q(widths(m,'pair',A,0,1)[1],B)<=6*((A+1)*h+up(6*h)) for A in (1,2,3,4))
    for A in (0,1,Q(6,5),Q(3,2)):
        if A*s+t+Q0-Q(widths(m,'joint',A,1,1)[1],B)>6*((A+2)*h+up(6*h)):return False
    if coarse or not L[0]:return True
    s=Q(1) if f==limit else s
    W=widths(m,'p')
    maxima=[min(s,(j*s+Q(W[j],B))/6) for j in range(6)]
    jumps=sorted((max(x-y,0) for x,y in zip(maxima[1:],maxima)),reverse=True)
    lim=12 if f==limit else f+6 if f==g else 6*cdiv(g,f)
    return 1+sum(b/x for b,x in zip(jumps,L))>=lim
@cache
def primes(n):
    q=2
    d={}
    while q<=n:
        if n%q==0:
            t=0
            while n%q==0:n//=q;t+=1
            d[q]=t
        q+=1
    return d
@cache
def squares(p):return {x*x%p for x in range(1,p)}
def modes(a,b):
    sf=primes(b)
    if len(sf)==1:
        if b==9:values=(2,)
        elif 2 in {x**3%b for x in range(1,b)}:values=(0,)
        else:values=(2,)
    else:values=(0,2)
    for i in values:
        j=0 if a%8==1 else 3
        yield ((lcm(a,b),(j-i)%6),(b,i),(a,j))
def delta(a,b):return a*(b*lcm(a,b))**2
def mainlocal(a,b,h):
    A=primes(a)
    P=primes(h)
    # Odd local norm condition for -h, split, inert and ramified.
    for p in set(A)|set(P):
        if p==2:continue
        k=P.get(p,0)
        if p in A:
            if (-h//p**k)*(-a//p)**(k%2)%p not in squares(p):return False
        elif k%2 and a%p not in squares(p):return False
        if not k:continue
        if p==3 and p in A:
            if k%2==0:return False
            continue
        if p==3 and a%3!=2:return False
        if k%2 and p%3!=1:return False
        if (k+A.get(p,0))%2 or (h*a//p**(k+A.get(p,0)))%p not in squares(p):return False
    t=P.get(2,0)
    if t and max(P)>3:return False
    if any(p not in A and k%2 for p,k in P.items()):return False
    if 3 in A and b%3 and t%2==0:return False
    inert=all(q[1][1] for q in modes(a,b))
    if t>=3 and (t%2 or A.get(2,0)==3):return False
    if inert and t==1 and A.get(2,0)==3:return False
    if inert and a%8==5 and t>=3 and isqrt(h)**2==h and t!=4:return False
    return True
def first_cut():
    disc=[d if d%4==1 else 4*d for d in range(2,300) if all(k==1 for k in primes(d).values())]
    cubic=[d for d in range(7,300) if all((p==3 and e==2) or (p%3==1 and e==1) for p,e in primes(d).items())]
    pairs=[(a,b) for a,b in product(sorted(disc),cubic) if a<300]
    assert len(pairs)==len(set(pairs))==3420
    reduced=[(a,b,m) for a,b in pairs for m in modes(a,b)
             if keep(m,6,6,Q(2,3),6*delta(a,b),coarse=True)]
    print('Parent cut',len(pairs),len({(a,b) for a,b,m in reduced}),'pairs',len(reduced),'phase records')
    assert len({(a,b) for a,b,m in reduced})==35
    return reduced
def sieve(reduced,limit):
    # The tail is unbounded. Only exact values below the endpoint get local tests.
    D=set()
    P=set()
    for a,b,m in reduced:
        H=[h for h in range(6,limit) if mainlocal(a,b,h)]+[limit]
        for g in H:
            N=max(g**6,g*delta(a,b)) if g==limit else lcm(g**6,g*delta(a,b))
            if (a,b,g)==(13,13,13):N=26**6
            t=Q(g-(2 if g==limit or g%2==0 else 1),g)
            if keep(m,g,g,t,N,True,limit=limit):P.add((a,b,g))
            for f in H:
                if g<f:break
                if f<g and (f%2 or (a,b) in ((5,7),(5,9))):continue
                if g<limit:
                    if f%2!=g%2 or g%f:continue
                    if g%6==0 and 9*f*f>g*(12*f-42):continue
                if keep(m,f,g,t,N,limit=limit):D.add((a,b,f,g))
    print('Threshold',limit,'positive',sorted(P))
    print('Threshold',limit,'descent',sorted(D))
    if limit==256:
        assert P=={(5,7,16),(5,7,121),(5,7,256),(5,9,16),(13,13,13),(13,13,16),(28,7,7)}
        assert D=={(5,7,16,16),(5,7,121,121),(5,7,256,256),(5,9,16,16),(5,9,256,256),
                   (8,7,49,49),(28,7,7,7),(56,7,7,7),(77,7,7,7)}
    else:
        assert all(a!=5 or (f==g and b in (7,9) and f>=16) for a,b,f,g in D)
        assert {(a,b,f,g) for a,b,f,g in D if a!=5}=={(8,7,49,49),(28,7,7,7),(56,7,7,7),(77,7,7,7)}
        assert {p for p in P if p[:2]!=(5,7) or p[-1]<121}=={(5,7,16),(5,9,16),(13,13,13),(13,13,16),(28,7,7)}
if __name__=='__main__':
    S=first_cut()
    sieve(S,256)
    sieve(S,512)
