"""All four pairs move. Relative characters, trace congruences and frames."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations_with_replacement, groupby
from math import isqrt, lcm, gcd

# Coordinates on 1, phi. Use scaled differences sqrt(5)*(small-row - large-row).
def mul(x,y):
    a,b=x
    c,d=y
    return a*c+b*d,a*d+b*c+b*d

def norm(x):
    a,b=x
    return a*a+a*b-b*b

def conj(x):
    a,b=x
    return a+b,-b

def pos(x):
    a,b=x
    t=2*a+b
    return (t>0 and (b>=0 or t*t>5*b*b)) or (b>0 and t<=0 and t*t<5*b*b)

def divides(x,y):
    return all(not v%norm(x) for v in mul(y,conj(x)))

@lru_cache(None)
def unit(n):
    if n<0:
        return mul((-1,1),unit(n+1))
    return mul((0,1),unit(n-1)) if n else (1,0)

def degree(j,k):
    return mul((-k,2*k) if j%2 else (k,0),unit(j))

@lru_cache(None)
def chars(j):
    a,b=unit(j)
    l=2*a+b
    return (b,l) if j%2 else (l,5*b)

def tr(j):
    a,b=unit(2*j)
    return 2*a+b

# Exact lower and upper rational bounds, used only in inequalities.
S=10**14
def root(x):
    assert x>=0
    return Q(isqrt(int(x*S*S))+1,S)

def ceilint(a,b):
    return -((-a)//b)

R5=isqrt(5*S*S)
@lru_cache(None)
def data(z):
    j,k=z
    a,b=chars(j)
    w,e=Q(a,k),Q(b,k)
    high=Q(ceilint(a*S-b*R5//5,2*k),S)
    return w,e,high

def pairs(cap):
    j=1
    while True:
        a,b=chars(j)
        if a>=cap:
            x,y=unit(j)
            assert pos((3*x-cap,3*y))
            break
        for k in range(max(3,a+1,b+1),cap):
            if j%2==0 and k%5:continue
            x,y=degree(j,k)
            if not pos((cap-x,-y)):break
            yield (j,k)
        j+=1

def residual(pp):
    return 1-sum(data(z)[0] for z in pp)

def square_cost(w,e,c,d):
    # y+y'=c, sqrt(5)(y'-y)=d. Cost y^2 F+(y')^2 F'.
    return (w*(5*c*c+d*d)-2*c*e*d)/(5*w*w-e*e)

LIMITS=((0,1),(2,2),(4,3))
def tail_test(pp,oo,m,inv):
    w=residual(pp)
    q=1-sum(o[0] for o in oo)
    R=8-sum(o[2] for o in oo)
    if R<0 or q*q>w*R or sum(o[0]**2 for o in oo)+q*q/m>1:
        return False
    for h,C in LIMITS:
        budget=C*C-sum((h*data(z)[1]+o[1])**2 for z,o in zip(pp,oo))
        if budget<0 or abs(h*w+q)>root(m*budget/5)+2*h*m*inv+2*root(R*m*inv):
            return False
    return True

def lengths(j,k):
    return (k,k,0) if j%2 else (3*k//5,2*k//5,-k//5)

@lru_cache(None)
def choices(z,m=1):
    j,k=z
    w,e,_=data(z)
    if k%2:
        return [(w,-e,square_cost(w,e,w,-e),None)]
    # p,q are the coefficients in phi^{-floor(j/2)} times the sum of m rows
    a,b=unit(-(j//2))
    l,r,_=lengths(j,k)
    def interval(x,t):
        h=isqrt(7*m*m*(t-x*x))
        return range(m*x-h+(m*x-h-m*t)%2,m*x+h+1,2)
    A,B=mul(unit(j//2),conj(degree(j,1)))
    M=m*k*(5 if j%2 else 1)
    result=[]
    for i,v in product(interval(a,l),interval(b,r)):
        x,y=mul((i,v),(A,B))
        if m*(2*x+y)**2>M*M or 25*m*y*y>M*M:continue
        c,d=Q(2*x+y,M),Q(-5*y,M)
        if any(m*(h*e+d)**2>C*C for h,C in LIMITS):continue
        cost=square_cost(w,e,c,d)
        if cost*m<=8:
            result.append((c,d,cost,(i,v)))
    return result

def indicators(pp):
    groups=[(z,len(list(g))) for z,g in groupby(pp)]
    for oo in product(*(choices(z,m) for z,m in groups)):
        yield tuple(o for o,(_,m) in zip(oo,groups) for _ in range(m))

def grouped(pp):
    # Use both block equations to solve for one unknown pair in the nontrivial blocks.
    def sign(j):return (0,1,-1)[j%3]
    groups=[(z,len(list(g))) for z,g in groupby(pp)]
    options=[z for z,m in groups if sign(z[0]) and not z[1]%2]
    if not options:
        yield from indicators(pp)
        return
    z=max(options,key=lambda t:t[1])
    r=pp.count(z)
    other=tuple(t for t in pp if t!=z)
    for oo in indicators(other):
        a,b,_=data(z)
        for t,o in zip(other,oo):
            if sign(t[0]):
                a-=(o[0]-data(t)[0])/r
                b+=(o[1]+data(t)[1])*sign(t[0])*sign(z[0])/r
        d=-b
        w,e,_=data(z)
        if r*a*a>1 or any(r*(h*e+d)**2>C*C for h,C in LIMITS):continue
        R=square_cost(w,e,a,d)
        if r*R>8:continue
        j,k=z
        # x = y*F. Test integrality, parity and the two norm bounds directly.
        i,v=mul(mul((a/2+d/10,-d/5),degree(j,k)),unit(-(j//2)))
        A,B=unit(-(j//2))
        l,m,_=lengths(j,k)
        if any((X*r).denominator!=1 or (X*r-t*r)%2 or
               (X-Y)**2>7*(t-Y*Y) for X,Y,t in ((i,A,l),(v,B,m))):continue
        it=iter(oo)
        yield tuple((a,d,R,(int(i*r),int(v*r))) if t==z else next(it) for t in pp)

def cost(pp):
    return sum(data(z)[1]**2 for z in pp)

def triples():
    small=sorted(pairs(1200),key=lambda z:-data(z)[2])
    allrows=sorted(pairs(10000),key=lambda z:-data(z)[2])
    assert len(set(data(z)[2] for z in allrows))==len(allrows)
    for a,b in zip(allrows,allrows[1:]):
        x,y=degree(*a)
        c,d=degree(*b)
        assert pos((c-x,d-y))
    for z in small:
        w,e,_=data(z)
        if e*e+5*max(Q(0),1-w-Q(6,1200))**2/3>1:continue
        assert 4*(1-w)>root(Q(27,5))+Q(24,1200)+2*root(Q(24,1200))
    assert 5>root(Q(36,5))+Q(32,1200)+2*root(Q(32,1200))
    prefixes=0
    nsmall=0
    for x in small:
        inv=data(x)[2]
        if 5>root(Q(36,5))+32*inv+2*root(32*inv):continue
        for y in small:
            inv2=data(y)[2]
            if inv2>inv or x==y==(1,3):continue
            pp=(x,y)
            w=residual(pp)
            b=1-cost(pp)
            if b<0 or 5*max(0,w-4*inv2)**2>2*b:continue
            if 5*max(0,w-Q(4,10000))**2<=2*b:
                assert not any(tail_test(pp,oo,2,Q(1,10000)) for oo in indicators(pp))
            prefixes+=1
            for z in allrows:
                u,e,p=data(z)
                if p>inv2 or u>=w:continue
                if e*e+5*max(0,w-u-2*p)**2>b:continue
                nsmall+=1
                yield pp+(z,)
    print("Golden prefixes",len(small),len(allrows),prefixes,nsmall)

def moments(weights,modulus):
    a=b=[1]*len(weights)
    for _ in range(2,7):
        a,b=b,[(t*w-v)%modulus for (_,t),v,w in zip(weights,a,b)]
        if sum(w*f for w,(f,t) in zip(b,weights))%modulus:return False
    return True

@lru_cache(None)
def factors(l):
    v=[]
    d=2
    while d*d<=l:
        if l%d==0:
            t=1
            while not l%d:
                t*=d
                l//=d
            v.append(t)
        d+=1
    if l>1:v.append(l)
    return v

@lru_cache(None)
def residues(modulus,parity):
    # Trace of u^n for n=3*parity (mod 6).
    a,b=tr(3*parity)%modulus,tr(3*parity+6)%modulus
    start=a,b
    seq=set()
    while True:
        seq.add(a)
        a,b=b,(tr(6)*b-a)%modulus
        if (a,b)==start:break
    return seq

def dyad(pp,oo,Z=None):
    # W has residues 1,u,u' according to the index mod 3.
    def sign(t):return (0,1,-1)[t%3]
    c=sum(o[0]-data(z)[0] for o,z in zip(oo,pp) if sign(z[0]))
    e=sum(sign(z[0])*(o[1]+data(z)[1]) for o,z in zip(oo,pp))
    if Z is None or not sign(Z[0]):return c==e==0
    W,D,_=data(Z)
    A=1-sum(o[0] for o in oo)
    B=-D-e*sign(Z[0])
    if A-W+c:return False
    if any((h*D+B)**2+sum((h*data(z)[1]+o[1])**2 for o,z in zip(oo,pp))>C*C
           for h,C in LIMITS):return False
    if square_cost(W,D,A,B)+sum(o[2] for o in oo)>8:return False
    # y_D=(A-B/sqrt(5))/2. The even codegree forces x_D=0 in residue.
    v=mul((A/2+B/10,-B/5),degree(*Z))
    return all(x.denominator==1 and x%2==0 for x in v)

def finite(pp,cases):
    L=lcm(*(k for j,k in pp))
    assert L<=30030 and max(j for j,k in pp)<=8
    base=[(L//k*chars(j)[0],tr(j)) for j,k in pp]
    M=L-sum(w for w,t in base)
    assert M>0 and residual(pp)>=Q(1,105)
    parities=[sum(j for j,k in pp)%2] if len(set(pp))==3 else [0,1]
    for n in range(1+max(j for j,k in pp),61):
        if n%2 not in parities:continue
        k,r=divmod(L*chars(n)[0],M)
        if r or k%2 or (n%2==0 and k%5):continue
        Z=n,k
        if k%L and not any(v%k==0 for j,v in pp):continue
        spec=pp+(Z,)
        if cost(spec)>1:continue
        x,y=degree(*Z)
        u,v=degree(*pp[-1])
        if not pos((x-u,y-v)):continue
        possible=[t for t in spec if all(divides(degree(*a),degree(*t)) for a in spec)]
        if not possible or not moments(base+[(M,tr(n))],L):continue
        cases['arith']+=1
        for oo in indicators(pp):
            if tail_test(pp,oo,1,data(Z)[2]) and dyad(pp,oo,Z):
                cases['short'].add((pp,Z))
                if Z not in possible:cases['other'].add((pp,Z))
                if any(t!=Z for t in possible):
                    # all orbits remaining after D,E have index one
                    for t in possible:
                        if t==Z:continue
                        v=list(pp)
                        v.remove(t)
                        assert all(j==1 for j,k in v)
                if pp==((1,4),)*3:
                    cases['repeat'].add(oo[0][3])
    for parity in parities:
        if cost(pp)+5*max(0,Q(M,L)-Q(2,10**25))**2>1:continue
        if any(not any(moments(base+[(M,t)],v) for t in residues(v,parity))
               for v in factors(L)):continue
        cases['cycles']+=1
        if any(tail_test(pp,oo,1,Q(1,10**25)) and dyad(pp,oo) for oo in grouped(pp)):
            cases['long'].add((pp,parity))

def sieve():
    cases=dict(arith=0, cycles=0, short=set(), long=set(), other=set(), repeat=set())
    for pp in triples():
        finite(pp,cases)
    for key,s in cases.items():
        print('Golden',key,sorted(s) if isinstance(s,set) else s)
    return cases

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def frames(pp):
    # Integral p,q with the given Gram blocks. Order columns inside equal prefixes.
    v=[]
    for j,k in pp:
        a,b=unit(-(j//2))
        m,n,h=lengths(j,k)
        v.extend([(m,a,0),(n,b,h)])
    rows=[]
    def dfs(t):
        if t==len(v):
            yield tuple(rows)
            return
        length,J,B=v[t]
        before=[(0,)]*8 if not rows else list(zip(*rows))
        N=[J]
        def rec(i,r):
            if i==8:
                if r==0 and all(dot(row,N)==(0 if j+1!=t else B)
                                for j,row in enumerate(rows)):
                    rows.append(tuple(N))
                    yield from dfs(t+1)
                    rows.pop()
                return
            x=isqrt(r)
            for l in range(-x if any(before[i]) else 0,
                           min(x,N[-1] if i>1 and before[i]==before[i-1] else x)+1):
                N.append(l)
                yield from rec(i+1,r-l*l)
                N.pop()
        if length>=J*J:
            yield from rec(1,length-J*J)
    yield from dfs(0)

def direction(pp,rows):
    L=lcm(*(k for n,k in pp))
    def coord(i,j):
        r=0
        for (n,k),a,b in zip(pp,rows[::2],rows[1::2]):
            r+=(L//k)*((a[i]*a[j]+b[i]*b[j]) if n%2 else
                       (2*a[i]*a[j]+b[i]*a[j]+a[i]*b[j]+3*b[i]*b[j]))
        return L*int(i==j)-r
    H=tuple(coord(0,i) for i in range(8))
    for i in range(1,8):
        w=tuple(H[0]*coord(i,j)-H[i]*H[j] for j in range(8))
        g=gcd(*w)
        if g:return H,tuple(x//g for x in w)
    raise AssertionError

def test_direction(pp,rows,Z):
    H,v=direction(pp,rows)
    if not all(v[1:]):return 'rational'
    L=lcm(*(k for j,k in pp))
    f=residual(pp)*dot(v,v)
    h=isqrt(int(f))
    assert f==h*h and H[0]%h==0
    A=H[0]
    for sign in (-1,1):
        coeff=[(a,sign*(A//h)*b) for a,b in zip(H,v)]
        if Z is None:
            assert any(abs(a*b)*chars(61)[1]-abs(a*a-b*b)>A*A*(L*(a*a+b*b))**2
                       for a,b in coeff)
        else:
            assert Z[0]%2
            x,y=unit(Z[0])
            ds=[(a+x*b,y*b) for a,b in coeff]
            if any(a%A or b%A for a,b in ds):continue
            assert any(not divides((a//A,b//A),degree(*Z)) for a,b in ds)
    return 'height' if Z is None else 'divisibility'

def positive(j,k):
    a,b=degree(j,k)
    # All three input dimensions are less than 500. The two real places bound
    # both coefficients of a simple, with room for the rounding of the box.
    assert pos((500-a,-b)) and pos((a,b))
    v=[]
    for y in range(1,23):
        for x in range(-46,47):
            X=x,y
            if not pos((x-1,y)) or pos((2-x,-y)) or not pos((2*x+y,0)):continue
            r,s=mul(X,X)
            if not pos((a-r,b-s)) or not pos(conj((a-r,b-s))):continue
            if divides(X,(a,b)):
                v.append((X,r,s,norm(X)))
    v.sort(key=lambda t:-t[1])
    def dfs(x,y,n,t,i):
        for ii in range(i,len(v)):
            d,r,s,u=v[ii]
            if x<r or x>r*t:continue
            if t==1:
                if (x,y,n)==(r,s,u):yield (d,)
            else:
                for row in dfs(x-r,y-s,n-u,t-1,ii):
                    yield (d,)+row
    yield from dfs(a-1,b,-1,7,0)

def repeated():
    assert not list(positive(3,6)) and not list(positive(4,20))
    rows=list(positive(5,20))
    count=0
    for ds in rows:
        a,b=zip(*ds)
        for sig in product((-1,0,1),repeat=7):
            if (dot(a,sig),dot(b,sig))!=(-7,-10):continue
            if any(i==0 and ds.count(l)<2 for i,l in zip(sig,ds)):continue
            count+=1
            for p in product((-1,0,1),repeat=7):
                if dot(p,p)==3 and dot(p,sig)==1:
                    assert (dot(a,p),dot(b,p))!=(-3,0)
    print("Golden repeated",len(rows),count)

def run():
    cases=sieve()
    assert cases['repeat']=={(4,2)}
    assert cases['other']=={(((1,3),(1,4),(1,12)),(3,6))}
    assert all(p==1 for t,p in cases['long'])
    repeated()
    counts=Counter()
    for pp,Z in sorted(cases['short'])+[(pp,None) for pp,p in sorted(cases['long'])]:
        if (pp,Z) in cases['other']:continue
        if len(set(pp))<3:
            assert Z in ((3,6),(4,20)) or (pp,Z)==(((1,4),)*3,(5,20))
            continue
        for rows in frames(pp):
            counts[test_direction(pp,rows,Z)]+=1
    print("Golden complementary frames",sorted(counts.items()))


if __name__=="__main__":
    run()
