"""Bounded supplementary lengths for a long quadratic intrinsic dimension.
Generate the lengths and indicator sums. Integer arithmetic throughout.
"""
from bisect import bisect_left, bisect_right
from collections import Counter, namedtuple
from fractions import Fraction as Fr
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm, prod
from quartic_field import quadratic_rays

Pair = namedtuple('Pair','g n u Y V m')
Row = namedtuple('Row','d pairs rational')
Block = namedtuple('Block','p m l a c y cost')
Table = namedtuple('Table','r G M T Q')
# Rational bounds on t, a, 2a+b, in units of 1/1000.
LOW = {5:275, 8:291, 12:421}
HIGH = {5:448, 8:570, 12:527}
AMIN = {5:40, 8:85, 12:150}
BASE = {5:295, 8:370, 12:630}
FUN = {5:3, 8:6, 12:4}
ODD = {5:5, 8:2, 12:6}
R = 10**9
ERROR = 260000  # .00026 in units of 1/R
LIMIT = 10**5


def ceil(n,d):
    return -((-n)//d)


def root(a,b=1):
    """An upper bound on R sqrt(a/b)."""
    return isqrt(max(0,a)*R*R//b)+1


def cap(d):
    return root(4,d)+ERROR


def bounds(d):
    # Check the separate mass lower bounds and lower bounds for 2a+b.
    assert 1000*cap(d) < {5:895,8:708,12:578}[d]*R
    u=AMIN[d]
    t=min(12*HIGH[d],7000-8*u)
    assert R*((12000-2*t)**2+2*(12000-t-24*u)**2) > (
        12000*cap(d)-R*t)*12000
    v=cap(d)+R*HIGH[d]//1000-R
    assert 2*R-v-isqrt(2*v*(2*R-v))-1>2*BASE[d]*(R//1000)


@cache
def sf(n):
    p=2
    while p*p<=n:
        while n%(p*p)==0:n//=p*p
        p += 1 if p==2 else 2
    return n


def axis(d,g):
    k=sf(d*g)
    return k if k%4==1 else 4*k


def axes():
    for n in range(2,2001):
        if sf(n)==n:
            g=n if n%4==1 else 4*n
            if g<=2000:yield g


def same_axis():
    # For g>=40 use V>=5 and 4(5+4)/(40*5)<.43^2.
    res=[]
    for g in axes():
        if g>=40:continue
        for n,X,Y,y in quadratic_rays(g,LIMIT+2,1):
            if Y:
                if gcd(g,4)*(y+2)*10000>43**2*g*(y-2):
                    res.append(g)
                break
    assert sorted(res)==[5,8,12,24]
    return res


def mass(p):
    return Fr(p.u,p.m)


@cache
def group(d,g,single=True):
    """Candidate primitive lengths. All one-pair tests here are necessary
    for a repeated pair too, by taking its average.
    """
    out=[]
    for n,X,Y,y in quadratic_rays(g,LIMIT+2,1):
        if not Y:continue
        V=y-2; u=X//n
        lo=ceil(1000*u,1000-LOW[d]-AMIN[d])
        hi=min(1000*u//AMIN[d],2*LIMIT//X)
        # Use the first column at g. At d retain the dimension term.
        bound=gcd(g,4)*R**2
        if g==d:bound-=d*(LOW[d]*(R//1000)-10)**2
        if bound<=0:continue
        lo=max(lo,isqrt(2*g*V*(R*u)**2//((V+4)*bound)))
        for m in range(lo,hi+1):
            if m*X>2*LIMIT or m*m*Y*Y*g>(2*LIMIT-m*X)**2:break
            if single and g!=d and (u*V)%m:continue
            if 2*g*V*(R*u)**2>bound*m*m*(V+4):continue
            # The large length error for the indicator is sqrt(16(a-delta)).
            a=ceil(R*u,m)
            delta=isqrt((u*R)**2*V//(m*m*(V+4)))
            slack=root(16*(a-delta),R)
            b=min(root(gcd(g,4),2*g),root(2,g)-delta)+slack
            if 2*a+b<BASE[d]*(R//1000):continue
            out.append(Pair(g,n,u,Y,V,m))
    return sorted(out,key=mass)


def square(d,p,q):
    if p==q:return True
    z=sf(p.g*q.g*p.n*q.n)
    return z==1 or z==sf(d) and p.g==q.g==d and d!=12


def both(d):
    fr=group(d,d)
    gs={g for g in axes() if g!=d and group(d,g)}
    for g in sorted(gs):
        other=axis(d,g)
        for ys in [fr]+([group(d,other)] if g>other and other in gs else []):
            for p,q in product(group(d,g),ys):
                if square(d,p,q):yield Row(d,(p,q),())
    for g in same_axis():
        ys=group(d,g,False)
        a=list(map(mass,ys))
        for i,p in enumerate(ys):
            lo=max(i,bisect_left(a,Fr(1000-HIGH[d],1000)-a[i]))
            hi=bisect_right(a,Fr(1000-LOW[d],1000)-a[i])
            for q in ys[lo:hi]:
                if not square(d,p,q):continue
                if g!=d and any((p.u*p.V**k*q.m+q.u*q.V**k*p.m)%(p.m*q.m)
                                for k in (1,2)):continue
                yield Row(d,(p,q),())


def mixed(d):
    for g in axes():
        for p in group(d,g):
            # lo/Z <= 1/h+1/k <= hi/Z
            Z=1000*p.m
            lo=max(AMIN[d]*p.m,(1000-HIGH[d])*p.m-1000*p.u)
            hi=(1000-LOW[d])*p.m-1000*p.u
            assert hi>0
            for h in range(max(4,Z//hi+1),2*Z//lo+1):
                if h*lo<=2*Z<=h*hi:yield Row(d,(p,),(h,h))
                a=max(h+1,ceil(h*Z,h*hi-Z))
                b=LIMIT if h*lo<=Z else min(LIMIT,h*Z//(h*lo-Z))
                if a>b:continue
                for y in ([1,d] if g==d and d!=12 else [1]):
                    k=sf(g*p.n*h*y)
                    for j in range(isqrt((a-1)//k)+1,isqrt(b//k)+1):
                        yield Row(d,(p,),(h,k*j*j))


def lengths(r):
    d,P,F=r
    M=lcm(*F,*(p.m for p in P))
    T=M-sum(M//h for h in F)-sum(p.u*(M//p.m) for p in P)
    if not LOW[d]*M<=1000*T<=HIGH[d]*M:return
    # q/M is an upper bound on Q, with an additional factor R.
    q=min((root(gcd(d,4),d)+ERROR)*M,cap(d)*M-T*R)
    a=abs(2*T-M)
    if q<a*R:return
    S=T*T+2*sum((p.u*(M//p.m))**2 for p in P)+4*sum((M//h)**2 for h in F)
    lower=max(a*M,2*S-M*M)
    if q*M<lower*R:return
    y=T*R-10*M
    if d*y*y>gcd(d,4)*(M*R)**2:return
    for g in {p.g for p in P}:
        # g delta^2 = (gY/nm)^2.
        z=2*sum(((M//p.m)*(g*p.Y//p.n))**2 for p in P if p.g==g)
        if R*R*z+(g*y*y if g==d else 0)>gcd(g,4)*(M*R)**2:return
    return M,T,lower,q


def residue(M,T,C):
    f=gcd(T,M)
    if C%f:return
    n=M//f
    return ((C//f)*pow(T//f,-1,n)%n,n)


def moment(r,M,T):
    d,P,F=r
    A=[p for p in P if p.g==d]
    x=residue(M,T,-sum(p.V*p.u*(M//p.m) for p in A))
    if x is None:return
    v,n=x
    for k in (2,3):
        if (T*v**k+sum(p.V**k*p.u*(M//p.m) for p in A))%M:return
    if (v+4)%gcd((T//gcd(T,2))**2,n):return
    return x


def valuation2(x):
    return (x & -x).bit_length()-1


@cache
def powers(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            h=1
            while n%p==0:n//=p;h*=p
            out.append((p,h))
        p+=1 if p==2 else 2
    if n>1:out.append((n,n))
    return tuple(out)


@cache
def two_order(t,p):
    """2-part exponent of the order of a norm-one unit of trace t at odd p."""
    b=p*p-1
    h=valuation2(b)
    a,c=2,t%p
    for v in bin(b>>h)[2:]:
        y=(a*c-t)%p
        if v=='0':a,c=(a*a-2)%p,y
        else:a,c=y,(c*c-2)%p
    for i in range(h+1):
        if a==2:return i
        a=(a*a-2)%p
    raise AssertionError


def scales(r,M,T,v,q):
    d,P,F=r
    lo,hi=0,2*(M*2000**2).bit_length()+1
    z=FUN[d]
    for p,y in powers(q):
        if p==2:continue
        a=two_order(z,p);b=two_order((v+2)%p,p)
        lo=max(lo,a-b)
        if b:hi=min(hi,a-b)
        if lo>hi:return
    for p,y in powers(T):
        if p==2:continue
        i=two_order(z,p)-1
        lo=max(lo,i);hi=min(hi,i)
        if lo>hi:return
    for n in (1,ODD[d]):
        if n==1 and hi==0 or n>1 and lo:continue
        H=lcm(*F,*(p.m*p.n//gcd(n,p.n) for p in P))
        h=H//M
        B=h*T
        if (v+4)%gcd(q,(B//gcd(B,2))**2):continue
        if any(p!=2 and not lo<=two_order(z,p)-1<=hi
               for p,y in powers(h)):continue
        yield n,B


def generate(d,c):
    bounds(d)
    for op in (both,mixed):
        for r in op(d):
            c['lists']+=1
            dat=lengths(r)
            if dat is None:continue
            c['lengths']+=1
            M,T,lo,q=dat
            u=moment(r,M,T)
            if u is None:continue
            c['moments']+=1
            if next(scales(r,M,T,*u),None) is None:continue
            c['scales']+=1
            yield r,dat


@cache
def pair_indicators(p,l):
    """Values for l copies of p and l copies of its conjugate.
    Write the sum at F, divided by W_f, as (a+b/sqrt(g))/2.
    """
    g,n,u,Y,V,m=p
    x=n*u
    odd=m*n%2
    out=[]
    for a in ([u*l] if odd else range(-m,m+1)):
        if n*a*a>8*m*l*x:continue
        radius=isqrt(32*g*m*l*x-4*g*n*a*a)
        C=g*Y*a
        for b in range(ceil(-C-radius,x),(-C+radius)//x+1):
            if 2*b*b>l*m*m*gcd(g,4):continue
            if odd and g==8 and n*b!=-g*l*Y:continue
            if (x*a+Y*b)%2 or (g*Y*a+x*b)%(2*g):continue
            T=(x*a+Y*b)//2
            S=(g*Y*a+x*b)//(2*g)
            if (T*T-g*S*S)%4:continue
            # sum c=(T+S sqrt(g))/2, (sum c)^2 == lF mod 2
            if (T*S-l*m*Y)%2 or (T*T+g*S*S-2*l*m*x-2*g*(T*S-l*m*Y))%8:continue
            cost=(x*(g*a*a+b*b)+2*g*Y*a*b)*R//(4*g*m*l)
            out.append(Block(p,m,2*l,u*l,a,b,cost))
    return out


@cache
def integer_indicators(h,l):
    if h%2:keys=[l]
    else:
        b=isqrt(8*h*l)
        keys=range(-2*(b//2),b+1,2)
    return [Block(h,h,l,l,z,0,z*z*R//(h*l)) for z in keys
            if 16*z*z+(l*h-4*z)**2<=4*l*h*h]


def selections(r,dat):
    d,P,F=r
    M,T,lo,q=dat
    H=q+(2*T-M)*R
    J=q+(M-2*T)*R
    assert 0<=H<=M*R//2 and 0<=J<=M*R
    intervals={}
    for l in (1,2):
        C=2*l*(4-l)
        h=isqrt(C*H*(2*M*R-H))
        j=isqrt(C*J*(2*M*R-J))
        # Outer intervals for 4(2a+b) and 4(2a-b), scaled by MR.
        intervals[l]=(l*(2*M*R-H)-h,2*l*M*R+h,-j,l*J+j)
    choices=[]
    for p in dict.fromkeys(P+F):
        pair=isinstance(p,Pair)
        n=P.count(p) if pair else F.count(p)
        raw=pair_indicators(p,n) if pair else integer_indicators(p,n)
        L=[]
        for b in raw:
            m=M//b.m
            if b.l==4:
                if M*(M-m*b.c)<lo or R*(M-m*b.c)>q:continue
            else:
                u,v,w,z=intervals[b.l]
                if not u<=4*R*m*(2*b.a+b.c)<=v:continue
                if not w<=4*R*m*(2*b.a-b.c)<=z:continue
            if pair:
                if 1000*(2*b.a+b.c)<BASE[d]*b.m*n:continue
                if p.g!=d and all(f.g==d or f==p for f in P):
                    if (b.c*p.V+p.u*p.Y*b.y)%(2*b.m):continue
                t=n*p.g*p.Y//p.n
                if (t+abs(b.y))**2>2*n*p.m*p.m:continue
            L.append(b)
        if not L:return
        choices.append(L)
    choices.sort(key=len)
    L=sorted(choices[-1],key=lambda b:b.c)
    mass=[b.c*(M//b.m) for b in L]
    for B in product(*choices[:-1]):
        free=M-sum(b.c*(M//b.m) for b in B)
        l=bisect_left(mass,free-q//R)
        u=bisect_right(mass,free-ceil(lo,M))
        for j in range(l,u):
            yield Table(r,B+(L[j],),M,T,free-mass[j])


def constant(table):
    r,G,M,T,Q=table
    H=Q+2*T-M
    J=Q+M-2*T
    a=[2*b.a*(M//b.m) for b in G]
    c=[2*b.c*(M//b.m) for b in G]
    w=[4//b.l for b in G]
    aa=4*T*T+sum(x*x*t for x,t in zip(a,w))
    cc=4*Q*Q+sum(x*x*t for x,t in zip(c,w))
    ac=4*T*Q+sum(x*y*t for x,y,t in zip(a,c,w))
    if cc>4*M*M or aa>4*M*M:return False
    if (4*M*M-cc)*(4*M*M-aa)<(4*T*M-ac)**2:return False
    if Q*Q*R+M*T*sum(b.cost for b in G)>8*M*T*R:return False
    if sum((2*x+y)**2*t for x,y,t in zip(a,c,w))>4*(4*M*M-H*H):return False
    if sum((2*x-y)**2*t for x,y,t in zip(a,c,w))>4*(4*M*J-J*J):return False
    return True


def axisdata(table):
    (d,P,F),G,M,T,Q=table
    data={}
    for g in {p.g for p in P}|{d}:
        Y=[b for b in G if isinstance(b.p,Pair) and b.p.g==g]
        t,x,y,u=0,0,0,0
        for b in Y:
            p=b.p
            # M sqrt(g) times the anti-coefficients, up to sign
            i=(b.l//2)*(M//p.m)*(g*p.Y//p.n)
            j=(M//p.m)*b.y
            a=4//b.l
            t+=a*i*i;x+=a*j*j;y+=a*(i-j)**2;u+=a*(i+j)**2
        if g==d:
            t=g*max(T*R-10*M,0)**2+t*R*R
            x=g*max(Q*R-ERROR*M,0)**2+x*R*R
            y=g*max((Q+T)*R-ERROR*M,0)**2+y*R*R
            u=g*max(abs(Q-T)*R-ERROR*M,0)**2+u*R*R
        else:
            t*=R*R;x*=R*R;y*=R*R;u*=R*R
        if max(t,x)>gcd(g,4)*(M*R)**2 or max(y,u)>4*(M*R)**2:return
        data[g]=t,y,u
    return data


def column(table,S,B):
    """First two isolated moments, with V at d not yet known."""
    (d,P,F),G,M,T,Q=table
    v=None
    for g in {p.g for p in P}|{d}:
        Y=[(x*(M//b.m),b.p.V) for b,x in zip(G,B)
           if isinstance(b.p,Pair) and b.p.g==g]
        a=-sum(z*y for z,y in Y)
        h=-sum(z*y*y for z,y in Y)
        if g!=d:
            if a%M or h%M:return
        else:
            v=residue(M,S,a)
            if v is None or (S*v[0]**2-h)%M:return
    return v


def consistent(u,v):
    return v is not None and (u[0]-v[0])%gcd(u[1],v[1])==0


def indicators(d,c):
    for r,dat in generate(d,c):
        M,T=dat[:2]
        v=moment(r,M,T)
        for table in selections(r,dat):
            c['sums']+=1
            if not constant(table):continue
            if not axisdata(table):continue
            c['columns']+=1
            G=table.G
            if sum((M//b.m)*(b.p.V*b.c+b.p.u*b.p.Y*b.y) for b in G
                   if isinstance(b.p,Pair) and b.p.g!=d)%(2*M):continue
            if not consistent(v,column(table,table.Q,[b.c for b in G])):continue
            c['indicator']+=1
            yield table


if __name__=='__main__':
    for d in (5,8,12):
        c=Counter()
        r=set(t.r for t in indicators(d,c))
        print(d,len(r),c,flush=True)
