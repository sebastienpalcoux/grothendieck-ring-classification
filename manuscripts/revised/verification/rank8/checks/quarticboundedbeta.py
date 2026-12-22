"""Constant projections, beta sums and the mixed product on the stabilizer.
Run quarticboundedunits.py for the combined check.
"""
from quarticbounded import *

Value = namedtuple('Value','b c trace norm')
Candidate = namedtuple('Candidate','table S H B exponents')
ZERO = (0,1)


def merge(x,y):
    a,m=x
    b,n=y
    d=gcd(m,n)
    if (b-a)%d:return
    l=n//d
    return (a+m*((b-a)//d*pow(m//d,-1,l)%l),m*l)


@cache
def progression(d,n,v):
    """Powers of epsilon with trace 2+v mod n, or -1 mod n if v=-1."""
    z=FUN[d]
    a,b=1,0
    solutions=[];k=0
    while True:
        if v==-1:
            good=(b*(2 if d==8 else 1))%n==0 and (
                a+b*{5:1,8:3,12:2}[d]+1)%n==0
        else:
            good=(2*a+z*b-2-v)%n==0
        if good:solutions.append(k)
        k+=1
        a,b=-b%n,(a+z*b)%n
        if a==1 and b==0:break
    return tuple((j,k) for j in solutions)


@cache
def possible(r,M,T,v,m):
    d=r.d
    t=moment(r,M,T)
    classes=set()
    for n,B in scales(r,M,T,*t):
        modes=sorted([(q,-1) for p,q in powers(B//gcd(B,2))]+
                     [(q,v%q) for p,q in powers(m)])
        P={(int(n!=1),2)}
        for q,j in modes:
            X=progression(d,q,j)
            P={w for a in P for b in X if (w:=merge(a,b)) is not None}
            if not P:break
        classes.update(P)
    return tuple(sorted(classes))


@cache
def amounts(block):
    l,m=block.l,block.m
    n=block.p.n if isinstance(block.p,Pair) else 1
    return tuple(j for j in range(1,m+1)
                 if n*j*j>=l*l and 16*j*j+(l*m-4*j)**2<=4*l*m*m)


def constants(table):
    r,G,M,T,Q=table
    w=(4,)+tuple(4//b.l for b in G)
    e=(2,)+tuple(b.l for b in G)
    a=(T,)+tuple(2*b.a*(M//b.m) for b in G)
    c=(Q,)+tuple(2*b.c*(M//b.m) for b in G)
    core=merge(moment(r,M,T),column(table,Q,[b.c for b in G]))

    def dot(x,y):
        return sum(i*j*k for i,j,k in zip(w,x,y))

    sizes=tuple(2*(M//b.m) for b in G)
    for B in product(*(amounts(b) for b in G)):
        S=M-sum(j*k for j,k in zip(B,sizes))//2
        if 100*S<=24*M:continue
        cost=S*S+(M-S)**2
        if 3*cost>(M+T+Q)*M or 2*cost>(M+T)*M:continue
        if (Q+3*M-4*T)*(M*M-cost)<2*M*(M-T)**2:continue
        b=(S,)+tuple(j*k for j,k in zip(B,sizes))
        Y=tuple(4*y-M*z for y,z in zip(b,e))
        den=32*M*M-dot(Y,Y)
        if den<0:continue
        l=tuple(2*S*y+(M-S)*(M*z-2*y) for y,z in zip(b,e))
        for i,j,t in ((1,0,2),(0,1,2),(1,1,3)):
            u=tuple(2*M*(i*ai+j*ci+(M if k==0 else 0))-t*x
                    for k,(ai,ci,x) in enumerate(zip(a,c,l)))
            t0=8*t*M*M*u[0]-dot(u,u)
            if t0<0 or t0*den<dot(u,Y)**2:break
        else:
            z=column(table,S,B)
            if z is None:continue
            base=merge(core,z)
            if base is None:continue
            if possible(r,M,T,*base):yield S,B,base


@cache
def values(d,p,l,b,single):
    if type(p)==int:return (Value(b,0,0,0),)
    g,n,u,Y,V,m=p
    x=u*n;out=[]
    h=isqrt(min(g*(n*b*b-l*l)//n,gcd(2,g)*m*m*l//4))
    for c in range(-h,h+1):
        if (x*b+Y*c)%2 or (g*Y*b+x*c)%(2*g):continue
        t=(x*b+Y*c)//2
        y=(g*Y*b+x*c)//(2*g)
        if (t*t-g*y*y)%4:continue
        N=(t*t-g*y*y)//4
        assert N>0
        if g!=d and single and (y<0 or (g*Y*y)%(n*m)):continue
        out.append(Value(b,c,t,N))
    return tuple(out)


def betas(table,S,B):
    (d,P,F),G,M,T,Q=table
    same=sum(p.g!=d for p in set(P))==1
    sets=[values(d,b.p,b.l,x,same) for b,x in zip(G,B)]
    for D in product(*sets):
        gap=sum((M//b.m)*(b.p.V*x.b+b.p.u*b.p.Y*x.c)
                for b,x in zip(G,D) if isinstance(b.p,Pair) and b.p.g!=d)
        if gap>=0 and gap%(2*M)==0:yield D


def position(table,axes,S,D):
    (d,P,F),G,M,T,Q=table
    N=M*R
    def bound(g):
        U=gcd(g,2)*N*N-sum((4//b.l)*(x.c*(N//b.m))**2
                             for b,x in zip(G,D) if isinstance(b.p,Pair) and b.p.g==g)
        if g in axes:
            a,v,v1=axes[g]
            U=min(U,(4*N*N-a)//2)
            if g%2==0:U=min(U,(4*N*N-max(v,v1))//2)
            if g%8==5:U=min(U,(4*N*N-v)//4)
            if g==d:
                y=isqrt(g*R*R)
                U=min(U,(2*N*N-y*M*((T+Q)*R-ERROR*M))//(2 if g==5 else 1))
        return isqrt(U//g)+1 if U>=0 else -1
    h=bound(d)
    if h<0:return
    u=max(N//50,(S*R-h)//2)
    v=min(S*R,ceil(S*R+h,2))
    g=next((p.g for p in P if p.g!=d),d)
    if g==d:
        a=b=N
    else:
        a,b=sorted((bound(g),bound(axis(d,g))))
        if a<0:return
        v=min(v,ceil(a+b,2)+2*M)
    if u>v:return
    return u,v,a,b


@cache
def rational(d,others,l,b):
    if l==1:return (b*b,)
    out=set()
    fields={d}
    if others:fields.update(others)
    for n in range(1,b*b//4+1):
        f=b*b-4*n
        if isqrt(f)**2==f or sf(f)==sf(d):
            out.add(b*b-2*n)
        elif not others or any(sf(f)==sf(g) for g in fields):
            out.add(2*n)
    return sorted(out)


def contributions(d,others,x,b):
    if type(b.p)==int:
        return rational(d,others,b.l,x.b)
    p=b.p
    if b.l==2:
        if p.g==d:return [x.trace*x.b-p.u*x.norm]
        return [p.u*x.norm]
    if p.g==d:return range(p.m)
    return range(2*p.u,p.u*x.norm+1,p.u)


def rows(table,S,D,base,box):
    r,G,M,T,Q=table
    d,P,F=r
    g=next((p.g for p in P if p.g!=d),d)
    other=() if g==d else (g,axis(d,g))
    choices=[contributions(d,other,x,b) for x,b in zip(D,G)]
    u,v,a,b=box
    for C in product(*choices):
        start=M-sum(z*(M//f.m) for z,f in zip(C,G))%M
        H=start
        while H*(T*R-2*M)*R<=(S*R)**2-u*u:
            vmax=min(v,isqrt((S*R)**2-H*(T*R-2*M)*R)+1)
            W=min(vmax+a,b-u+2*M,ceil(a+b,2))
            if W>=0 and (S*R-vmax)**2-H*T*R*R<=W*W:
                w=column(table,H,C)
                if w is not None:
                    x=merge(base,w)
                    if x is not None:
                        y=possible(r,M,T,*x)
                        if y:yield Candidate(table,S,H,D,y)
            H+=M


def candidates(d,c,data=None):
    if data is None:data=indicators(d,c)
    for table in data:
        axes=axisdata(table)
        for S,B,base in constants(table):
            c['constant']+=1
            for D in betas(table,S,B):
                c['beta']+=1
                box=position(table,axes,S,D)
                if box is None:continue
                c['position']+=1
                for r in rows(table,S,D,base,box):
                    c['product']+=1
                    yield r


def completion(y):
    """Complete the seven constant matrices as in quarticsignedsame.
    The group sums, scales and multiplicities may now be quadratic.
    """
    from quarticsignedsame import add, psd, entries
    (_,G,M,T,Q),S,H,D,_=y
    m=[b.l for b in G]
    f=[b.m for b in G]
    a=[Fr(2*b.a,b.m) for b in G]
    v=[Fr(2*b.c,b.m) for b in G]
    b=[Fr(2*x.b,y.m) for x,y in zip(D,G)]
    c=[Fr(u,2)-z for u,z in zip(m,b)]
    s,t,q=Fr(S,M),Fr(T,M),Fr(Q,M)
    n=len(f)
    rows=[]
    for r,h,k in ((-1,0,0),(0,-1,0),(1,0,2),(0,1,2),(1,1,3),(2,1,0),(-2,1,0)):
        g=1+r*t+h*q-k*(s*s+(1-s)**2)
        w=[r*x+h*y-k*(s*z+(1-s)*u) for x,y,z,u in zip(a,v,b,c)]
        if g<0 or g==0 and any(w):return False
        L=[[k*(b[i]*b[j]+c[i]*c[j])+(w[i]*w[j]/g if g else 0)-
            (m[i] if i==j else 0) for j in range(n)] for i in range(n)]
        rows.append((r,h,L))
    checks=[(h,L) for r,h,L in rows if not r]
    for r,h,L in rows:
        for p,q,W in rows:
            if r>0>p:checks.append((r*q-p*h,add(W,L,r,-p)))
    lo,hi=[],[]
    for h,L in checks:
        if h:
            (lo if h>0 else hi).append([[Fr(x,h) for x in row] for row in L])
        elif not psd([[-x for x in row] for row in L]):return False
    for V in entries(f,[u-2*z for u,z in zip(m,v)],lo,hi):
        lower,upper=[],[]
        for r,h,L in rows:
            if r:
                (lower if r>0 else upper).append(add(L,V,Fr(1,r),Fr(-h,r)))
        if next(entries(f,[u-2*z for u,z in zip(m,a)],lower,upper),None):return True
    return False
