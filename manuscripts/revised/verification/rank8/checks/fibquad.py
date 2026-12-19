"""Quadratic dimension with one Fibonacci generator and no lines.

Four labels over phi are encoded by (k,m), for full length
m phi^k times sqrt(5) at odd k.  Vectors in the arithmetic
section use the basis 1,phi.  Axis comparisons of real numbers
in the first sieve sometimes use 1,sqrt(5), always explicitly.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, combinations, product
from functools import cache
from math import isqrt, lcm
from collections import Counter

ONE=(1,0)
ZERO=(0,0)
N=(2,1)
ROOT=(-1,2)


def mul(x,y):
    a,b=x
    c,d=y
    return a*c+b*d,a*d+b*c+b*d


def add(*vs):
    return tuple(map(sum,zip(*vs)))


def scale(x,a):
    return a*x[0],a*x[1]


def conj(x):
    return x[0]+x[1],-x[1]


def norm(x):
    a,b=x
    return a*a+a*b-b*b


def div(x,y):
    a,b=mul(x,conj(y))
    n=norm(y)
    return Q(a,n),Q(b,n)


def integral(x):
    return x[0]%1==0 and x[1]%1==0


def above(a,b):
    """Test a+b*sqrt(5)>0."""
    if not b:
        return a>0
    if b>0:
        return a>=0 or a*a<5*b*b
    return a>0 and a*a>5*b*b


def pos(x):
    return above(2*x[0]+x[1],x[1])


def tp(x):
    return pos(x) and pos(conj(x))


@cache
def phi(k):
    if k==0:
        return ONE
    if k<0:
        return scale(conj(phi(-k)),(-1)**(-k))
    if k==1:
        return 0,1
    return mul(phi(k//2),phi(k-k//2))


def traceunit(k):
    a,b=phi(2*k)
    return 2*a+b


@cache
def full(I):
    k,m=I
    return scale(mul(phi(k),ROOT if k%2 else ONE),m)


def fnorm(I):
    k,m=I
    return m*m*(5 if k%2 else 1)


@cache
def relative(I):
    x=div(full(I),N)
    assert integral(x)
    return tuple(map(int,x))


def good(I):
    k,m=I
    if m<=0 or not k%2 and m%5:
        return False
    if fnorm(I)<45 or I==(-1,3):
        return False
    return tp(add(relative(I),(-1,0)))


def orbit(k):
    a,b=full((k,1))
    d=5 if k%2 else 1
    assert (2*a+b)%d==0 and 5*b%d==0
    return (2*a+b)//d,5*b//d


CO={k:orbit(k) for k in range(-100,101)}


def mass(I):
    k,m=I
    c,w=CO[k]
    return Q(c,m),Q(w,m)


def budget(rows):
    return 1-sum(mass(i)[1]**2 for i in rows)


def aligned(i,j):
    """Return True if the smaller overlap at i is at least that at j."""
    a,m=i
    b,n=j
    c,w=CO[a]
    d,t=CO[b]
    return not above(abs(w)*n-abs(t)*m,d*m-c*n)


def short(L):
    # For k of absolute value at least 21 the larger length exceeds 10000.
    assert pos(add(phi(21),(-10000,0)))
    for k in range(-20,21):
        c,w=CO[k]
        for m in range(3,L+1):
            if above(L*abs(w),2*m-L*c):
                break
            # w^2 + (m-w)^2/3 <= m^2
            if 3*w*w+(m-w)**2<=3*m*m and good((k,m)):
                yield k,m


def residual(A,B,x,y,cap):
    # cap >= max(0,A+B sqrt(5))^2/x + max(0,y[0]+y[1] sqrt(5))^2/(2-x)
    C,D=y
    if not above(A,B):
        A=B=0
    if not above(C,D):
        C=D=0
    if (x==0 and (A or B)) or (x==2 and (C or D)):
        return False
    h=max(x,1)
    k=max(2-x,1)
    return not above((A*A+5*B*B)*k+(C*C+5*D*D)*h-cap*h*k,
                     2*(A*B*k+C*D*h))


def only_one(I):
    # min(p_j,p'_j)<10^-4 at all three other positions.
    i,m=I
    c,w=CO[i]
    L=10000
    a=(w-m)*L
    b=(m-c)*L-6*m
    assert above(a,b) and above(-a,b)
    for j in (1,2):
        # two residual squares with counts j,3-j.
        if not above(3*(a*a+5*b*b)-4*(m*m-w*w)*L*L*j*(3-j),
                     2*a*b*(3-2*j)):
            yield I,j


def two_rows(first):
    # The two largest minima. Use a common denominator 2*sqrt(5)*m*n.
    pool=list(short(10000))
    for I in first:
        i,m=I
        c,w=CO[i]
        for J in pool:
            j,n=J
            if not aligned(I,J):
                continue
            d,t=CO[j]
            cap=4*((m*m-w*w)*n*n-t*t*m*m)
            if cap<0:
                continue
            a=w*n+t*m-m*n
            b=m*n-c*n-d*m
            if not above(a,b) or not above(-a,b):
                continue
            e=2*abs(t)*m
            g=b-2*d*m
            if any(residual(a+e,g,h,(-a+e,g),cap) for h in range(3)):
                yield I,J
    for m in (6,10):
        yield (1,2),(1,m)


def complete(pair,large):
    # s=R+R', t=sqrt(5)(R'-R)
    I,J=pair
    a,b=mass(I)
    c,d=mass(J)
    s,t=1-a-c,1-b-d
    cap=1-b*b-d*d
    if 2*cap<t*t:
        return
    L=lcm(s.denominator,t.denominator)
    A,B=int(s*L),int(t*L)
    # Equal indices. In this case 1/m+1/n=A/(C_k L).
    for k,(u,w) in CO.items():
        if u*B!=w*A:
            continue
        if 5*s*s+t*t-20*s*s/(traceunit(7)+2)<=2*cap:
            large.add((I,J,k))
        X=u*L
        for m in range(1+X//A,1+2*X//A):
            v=A*m-X
            if m*X%v:
                continue
            n=m*X//v
            if good((k,m)) and good((k,n)) and w*w*Q(n*n+m*m,(m*n)**2)<=cap:
                yield I,J,(k,m),(k,n)
    # Distinct indices. Cramer's rule gives the scales.
    ratios=[(k,u*B-w*A) for k,(u,w) in CO.items()]
    for i,x in ratios:
        if x>=0:
            continue
        u,w=CO[i]
        for j,y in ratios:
            if y<=0 or i<=j:
                continue
            v,z=CO[j]
            det=(w*v-z*u)*L
            if det%y or det%x:
                continue
            m,n=det//y,det//(-x)
            if not good((i,m)) or not good((j,n)):
                continue
            if Q(w*w,m*m)+Q(z*z,n*n)>cap:
                continue
            if m==n and (i-j)%2==0 and i-j>=14:
                assert (I,J,(i+j)//2) in large
                continue
            yield I,J,(i,m),(j,n)


def distinct_square(r):
    # Distinct over phi implies all four rows are defined over Q(sqrt(5)).
    if len(set(r))<len(r):
        return True
    a=1
    for k,m in r:
        a*=m
    return sum(k for k,m in r)%2==0 and (isqrt(a)**2==a or 5*isqrt(a//5)**2==a)


def odd(r):
    return tuple(sorted(i for i in r if i[1]%2))


def moment(r):
    return all(integral(add(*(div(phi(2*j*k),relative((k,m))) for k,m in r)))
               for j in (-2,-1,2,3))


def signed(r):
    M=max(map(fnorm,r))
    if M<80 or M%2 or any(M%fnorm(i) for i in r):
        return False
    return len(odd(r))<=2 and distinct_square(r) and moment(r)


@cache
def shapes(h):
    # Representatives up to sign of nonzero coordinates with
    # Tr(x^2)<=Tr(h-1) and x^2<h at both places.
    a,b=h
    limit=2*a+b-2
    out=[]
    for j in range(0,isqrt(2*limit//5)+1):
        k=isqrt(2*limit-5*j*j)
        for u in range((-k-j)//2,(k-j)//2+1):
            x=u,j
            if x==ZERO or not j and u<0:
                continue
            if (2*u+j)**2+5*j*j>2*limit:
                continue
            if tp(add(h,scale(mul(x,x),-1))):
                out.append(x if pos(x) else scale(x,-1))
    return tuple(sorted(out))


@cache
def dimensions(I):
    h=relative(I)
    signs=[x for x in shapes(h) if pos(add(x,(-2,0))) and x[1]>0
           and 2*x[0]+x[1]>0]
    d={mul(x,x):x for x in signs}
    out=[]
    for x,y in combinations_with_replacement(signs,2):
        a=add(h,(-1,0),scale(mul(x,x),-1),scale(mul(y,y),-1))
        z=d.get(a)
        if z and y<=z:
            out.append((x,y,z))
    return tuple(out)


def spectra(r):
    M=max(map(fnorm,r))
    t=max(abs(i) for i,m in r)
    assert M<5*(traceunit(20)-2)
    for n in range(max(1,t),20):
        minimum=5*(traceunit(n)-2)
        if M<minimum:
            break
        choices=[(i,m) for i in range(-n+1,n+1) for m in range(1,isqrt(M)+1)
                 if M%fnorm((i,m))==0 and good((i,m))]
        for D in choices:
            if D[0]!=n or D[1]%2 or fnorm(D)<minimum:
                continue
            if not pos(add(relative(D),(-13,0))):
                continue
            if n==t and (D not in r or sum(abs(i)==n for i,m in r)>1):
                continue
            if not dimensions(D):
                continue
            if n==t:
                if (1,2) not in r:
                    yield D,r
                continue
            options={I:mass(I) for I in choices if I[0]!=n}
            a,b=mass(D)
            inverse={v:k for k,v in options.items()}
            assert len(inverse)==len(options)
            for i,j in combinations_with_replacement(options,2):
                x,y=options[i]
                u,v=options[j]
                k=inverse.get((1-a-x-u,1-b-y-v))
                if k is None or k<j:
                    continue
                ids=tuple(sorted((D,i,j,k)))
                if budget(ids)>=0 and odd(r)==odd(ids) and moment(ids):
                    yield D,ids


@cache
def rows(I):
    h=relative(I)
    sh=shapes(h)
    vals=set(sh+tuple(scale(x,-1) for x in sh)+(ZERO,))
    d={mul(x,x):x for x in sh+(ZERO,)}
    out=[]
    for x,y in product(sorted(vals),repeat=2):
        a=add(h,(-1,0),scale(mul(x,x),-1),scale(mul(y,y),-1))
        z=d.get(a)
        if z:
            for w in sorted(set((z,scale(z,-1)))):
                out.append((x,y,w))
    return tuple(out)


def orth(x,y):
    return add(ONE,*(mul(i,j) for i,j in zip(x,y)))==ZERO


def triples(rr,r):
    for i,j,k in combinations_with_replacement(range(3),3):
        yield add(*(div(mul(mul(w[i],w[j]),w[k]),relative(a))
                    for w,a in zip(rr,r)))


def repeated(rr,r,I,dual):
    # Entries of the sum and the square of the difference are determined.
    H=relative(I)
    val=[scale(mul(H,add(*(div(w[i],relative(a)) for w,a in zip(rr,r)))),-1)
         for i in range(3)]
    def dif(i,j):
        b=add(ONE if i==dual[j] else ZERO,
              *(scale(div(mul(w[i],w[j]),relative(a)),-1)
                for w,a in zip(rr,r)))
        return add(scale(mul(H,b),2),scale(mul(val[i],val[j]),-1))
    for W,(i,j,k) in zip(triples(rr,r),combinations_with_replacement(range(3),3)):
        t=add(mul(mul(val[i],val[j]),val[k]),
              mul(val[i],dif(j,k)),mul(val[j],dif(i,k)),mul(val[k],dif(i,j)))
        yield add(W,div(t,scale(H,4)))


def tensors(D,r,counts):
    U=[j for j in r if j!=D and r.count(j)==1]
    assert len(U) in (1,3)
    for d in dimensions(D):
        counts['dimension triples']+=1
        for rr in product(*[tuple(z for z in rows(j) if orth(z,d)) for j in U]):
            if not all(orth(y,z) for y,z in combinations(rr,2)):
                continue
            a,b=[d]+list(rr),[D]+U
            duals=[(0,1,2)]
            for i,j in combinations(range(3),2):
                if d[i]==d[j] and all(w[i]==w[j] for w in rr):
                    duals.append(tuple(j if k==i else i if k==j else k for k in range(3)))
            for dual in duals:
                V=tuple(triples(a,b) if len(a)==4 else
                        repeated(a,b,next(i for i in r if r.count(i)==2),dual))
                if not all(integral(v) for v in V):
                    continue
                counts['integral']+=1
                yield r,d,dual,tuple((int(x),int(y)) for x,y in V)


def sphere(k,signed_entries=False):
    values=shapes(add(ONE,k))
    if signed_entries:
        values+=tuple(scale(x,-1) for x in values)+(ZERO,)
    for v in product(values,repeat=3):
        if add(*(mul(x,x) for x in v))==k:
            yield v


def long_planes(c,q):
    # p=q h, z=q v.  Every coordinate of v is positive.
    rows=0
    for z in sphere(mul(mul(q,q),c)):
        if list(z)!=sorted(z):
            continue
        for p in sphere(mul(mul(q,q),add(c,(-1,0))),True):
            if add(*(mul(x,y) for x,y in zip(z,p)))!=ZERO:
                continue
            rows+=1
            for l in range(7,46):
                d=tuple(div(add(a,mul(phi(l),b)),q) for a,b in zip(p,z))
                e=tuple(div(add(a,scale(mul(phi(-l),b),-1)),q) for a,b in zip(p,z))
                if not all(integral(x) for x in d+e):
                    continue
                if not all(pos(add(x,(-2,0))) for x in d):
                    continue
                for v,t in ((d,l),(e,-l)):
                    E=mul(mul(N,c),add(ONE,phi(2*t)))
                    assert not all(x!=ZERO and integral(div(E,x)) for x in v)
    return rows


def run():
    first=list(short(80))
    assert [(i,j) for I in first for i,j in only_one(I)]==[((1,3),1)]
    pairs=set(two_rows(first))
    assert max(i[1]*j[1] for i,j in pairs)==630
    large=set()
    allrows=set(tuple(sorted(r)) for pair in sorted(pairs) for r in complete(pair,large))
    filt=[r for r in sorted(allrows) if signed(r)]
    print('Quadratic Fibonacci, first, pairs, spectra, retained:',
          len(first),len(pairs),len(allrows),len(filt))
    print('Long families',sorted(large))
    assert len(large)==12
    print('Long planes',[long_planes(c,q) for c,q in
                         [((2,0),ROOT),((2,0),(2,0)),(conj(N),(2,0)),((3,0),ONE)]])
    trials=sorted(set(s for r in filt for s in spectra(r)))
    print('Ordinary dimension and spectra',trials)
    counts=Counter()
    tests=[t for D,r in trials for t in tensors(D,r,counts)]
    print('Relative tensors',dict(counts),tests)
    assert all(any(min(v)<0 for v in t[-1]) for t in tests)


if __name__=='__main__':
    run()
