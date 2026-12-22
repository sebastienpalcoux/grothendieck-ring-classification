"""Small pair of signed reciprocals at a generator, bounded lengths.
Run this script from anywhere with Python >=3.10 and a C++17 compiler.
No numerical library, generated file or input table is used.
"""
import os
from pathlib import Path
from subprocess import run as invoke, PIPE
from tempfile import TemporaryDirectory
from quartic_field import (Field, ONE, conjugate, divide, minus, plus,
    positive_pell, primes, quadratic_rays, relative_generator, rotate)
from quarticboundedbeta import (Pair, Row, Counter, R, cache, ceil, constant,
    consistent, gcd, isqrt, lcm, merge, prod, product, progression, residue,
    root, selections, sf, valuation2, values)
from quarticinvolutionfixed import mom
from quarticbounded import powers
from quarticgeneratormatrix import sums

B={5:20,8:16}
GRID=10**12
EPS=GRID//10**7
STEP=GRID//200


@cache
def parity(p):
    # The parity keys in (qgenparity), one occurrence of the pair.
    return frozenset((q,p.V%q) for q,m in powers(p.m)
                     if 2*p.g%q and p.V*(p.V+4)%q and isqrt(m)**2!=m)


def profiles(d,L=100000):
    top={5:545,8:570}[d]
    low={5:367,8:292}[d]
    gs=[]
    for n,X,Y,W in quadratic_rays(d,L+1,1):
        if Y:
            u=X//n
            for m in range(ceil(u*1000,1000-low-85),min(u*1000//85,2*L//X)+1):
                if m*m*d*Y**2>(2*L-m*X)**2:break
                if 2*(d*Y//n)**2>gcd(d,4)*m*m:continue
                gs.append(Pair(d,n,u,Y,W-2,m))
    for j,p in enumerate(gs):
        for q in gs[j:]:
            if parity(p)!=parity(q):continue
            a=(p.u*q.m+q.u*p.m)*1000
            if (1000-top)*p.m*q.m<=a<=(1000-low)*p.m*q.m:
                yield Row(d,(p,q),())
        if parity(p):continue
        Z=1000*p.m
        lo=max(85*p.m,(1000-top)*p.m-1000*p.u)
        hi=(1000-low)*p.m-1000*p.u
        for h in range(max(4,Z//hi+1),2*Z//lo+1):
            if h*lo<=2*Z<=h*hi:yield Row(d,(p,),(h,h))
            a=max(h+1,ceil(h*Z,h*hi-Z))
            b=L if h*lo<=Z else min(L,h*Z//(h*lo-Z))
            if b<a:continue
            for z in [1,d]:
                k=sf(p.n*h*z)
                for f in range(isqrt((a-1)//k)+1,isqrt(b//k)+1):
                    yield Row(d,(p,),(h,f*f*k))


def data(r):
    d,P,F=r
    M=lcm(*F,*(p.m for p in P))
    T=M-sum(M//h for h in F)-sum(p.u*(M//p.m) for p in P)
    q=(root(8,B[d])+10)*M-T*R
    a=abs(2*T-M)
    if q<a*R:return
    S=T*T+2*sum((p.u*(M//p.m))**2 for p in P)+4*sum((M//h)**2 for h in F)
    lower=max(a*M,2*S-M*M)
    if q*M<lower*R:return
    z=2*sum(((M//p.m)*(d*p.Y//p.n))**2 for p in P)
    if z>gcd(d,4)*M*M:return
    return M,T,lower,q

def lengths(d,c):
    for r in profiles(d):
        c['lists']+=1
        v=data(r)
        if not v:continue
        c['cap']+=1
        M,T=v[:2]
        a=sum((M//p.m)*p.u*p.V*(p.V+4) for p in r.pairs)
        b=sum((M//p.m)*p.u*(p.V*(p.V+4))**2 for p in r.pairs)
        w=residue(M,T,-a)
        if w is None or (T*w[0]**2+b)%M:continue
        c['mom0']+=1
        yield r,v,w

def indicators_gen(d,c):
    for r,v,w in lengths(d,c):
        for table in selections(r,v):
            c['table']+=1
            if not constant(table):continue
            c['constant']+=1
            G,M,T,Q=table[1:]
            u=mom(table,Q,[b.c for b in G])
            if not consistent(w,u):continue
            z=merge(w,u)
            c['indicator']+=1
            yield table,z


def bounds(table,S=None,Y=None):
    """First quadratic and faithful bounds. K,J,N,U,V have scale M^2.
    If no beta differences are given, keep only the other two columns.
    """
    d=table.r.d
    b=B[d]
    M=table.M
    m=M*M
    L=2 if d==5 else 1
    G=GRID
    T=G*table.T//M
    Q=G*table.Q//M
    if S is None:
        h=2*(table.T+table.Q)-M
        if h<0:return
        s=G//2-isqrt(G*G*h//(12*M))-1
    else:s=G*S//M
    f=isqrt((b//2)*G*G)
    O=((2*G+EPS)*G-f*(T+Q))//b
    if O<0:return
    P=max(0,s-2*(isqrt(O)+1)-2)
    groups=[(4//z.l, (M//z.m)*(z.l//2)*(d*z.p.Y//z.p.n),
             (M//z.m)*z.y, (M//z.m)*Y[i].c if Y else 0)
            for i,z in enumerate(table.G) if isinstance(z.p,Pair)]
    N=gcd(d,2)*m-sum(c*x*x for c,y,z,x in groups)
    U=gcd(d,4)*m-sum(c*y*y for c,y,z,x in groups)
    V=gcd(d,4)*m-sum(c*z*z for c,y,z,x in groups)
    if min(N,U,V)<0 or d*m*P*P>N*G*G:return
    data=[]
    bound=N*G*G//(d*m)
    for sign in ([1] if d==5 else [-1,1]):
        K=4*m-sum(c*(-y+sign*z)**2 for c,y,z,x in groups)
        J=sum(c*(-y+sign*z)*x for c,y,z,x in groups)
        if N==0 and J:return
        # K - J^2/N if N is nonzero
        a,h=(K*N-J*J,N) if N else (K,1)
        bound=min(bound,a*G*G//(h*2*L*d*m))
        if bound<P*P:return
        data.append((sign,K,J))
    return (T,Q,s,f,L,d*m,N,U,V,bound,O,data)


def rows(d,c):
    for table,w in indicators_gen(d,c):
        if not bounds(table):continue
        c['preliminary']+=1
        for S,Z in sums(table):
            a=mom(table,S,Z)
            if a is None:continue
            h=merge(a,w)
            if h is None or not bounds(table,S):continue
            c['constant sums']+=1
            k,m=h
            classes=((0,1),) if m==1 else progression(d,m,k)
            r=table.r
            v=r.pairs+r.rational
            if len(v)==len(set(v)):
                e=sf(d*prod(p.g*p.n for p in r.pairs)*prod(r.rational))
                assert e in (1,sf(d))
                classes=tuple(y for x in classes if (y:=merge(x,(int(e!=1),2))))
            if not classes:continue
            c['progressions']+=1
            for Y in product(*(values(0,z.p,z.l,a,False) for z,a in zip(table.G,Z))):
                if all((y.trace if isinstance(z.p,Pair) else y.b)==z.l
                       for z,y in zip(table.G,Y)):continue
                h=bounds(table,S,Y)
                if not h:continue
                c['nonconstant']+=1
                yield table,S,Y,h,classes


@cache
def units(d):
    K=Field((d,B[d],B[d]))
    r={5:(32,0,0,-8),8:(80,24,32,16)}[d]
    a,b=next(positive_pell(d,10))
    assert K.integral(r) and all(K.sign(z)>0 for z in K.orbit(r))
    assert K.mul(r,conjugate(r))==(8*a,8*b,0,0)
    u=relative_generator(K.ds)
    return K,r,u,rotate(u)


@cache
def repeated(t,x):
    """Contributions to M(tau(X_0 X_1)-H) from two identical pairs."""
    b=t.G[0]
    d=t.r.d
    p=b.p
    assert b.l==4 and t.M==p.m
    assert (d*p.Y*x.b+p.u*p.n*x.c)%(2*d)==0
    y=(d*p.Y*x.b+p.u*p.n*x.c)//(2*d)
    K=units(d)[0]
    vals=set()
    # Both beta values over F lie in the quadratic field.
    for j in range(2,x.trace):
        for w in range(-j,j+1):
            N=j*j-d*w*w
            N1=(x.trace-j)**2-d*(y-w)**2
            if min(N,N1)>0 and N%4==0 and N1%4==0:
                vals.add((N+N1)//4*p.u)
    # One orbit of four beta values. Include both choices of generator.
    F=(8*p.u*p.n,8*p.Y,0,0)
    for m in range(-4*x.trace,4*x.trace+1):
        for n in range(-4*x.trace,4*x.trace+1):
            beta=(4*x.trace,4*y,m,n)
            if not K.integral(beta) or not all(K.sign(z)>0 for z in K.orbit(beta)):continue
            for beta1 in (rotate(beta),conjugate(rotate(beta))):
                v=4*K.mul(K.mul(beta,beta1),rotate(F))[0]
                assert v%(p.n*16)==0
                vals.add(v//(p.n*16))
    return vals


def Hlist(t,Y):
    M=t.M
    d=t.r.d
    C={0}
    for b,x in zip(t.G,Y):
        if isinstance(b.p,Pair):
            h=repeated(t,x) if b.l==4 else [b.p.u*x.norm]
        elif b.l==2:
            h=[]
            for i in range(1,x.b*x.b//4+1):
                n=x.b*x.b-4*i
                if isqrt(n)**2==n:h.append(x.b*x.b-2*i)
                elif sf(n)==sf(d):h.append(2*i)
        else:h=[x.b*x.b]
        C={(v+z*(M//b.m))%M for z in h for v in C}
    return tuple(sorted(M-k for k in C))


def base(t,S,Y):
    z=sum((b.p.V*x.b+b.p.u*b.p.Y*x.c)*(t.M//b.m)
          for b,x in zip(t.G,Y) if isinstance(b.p,Pair))
    assert z%2==0
    return S-z//2


def boxes(d,h):
    """Bounds for z and w on the GRID lattice. A capital letter as an
    interval endpoint denotes an upper bound. Q,T,s are lower bounds.
    """
    T,Q,s,f,L,D,N,U,V,bound,O,data=h
    b=B[d]
    G=GRID
    wmin=max(0,(s-isqrt(bound)-1)//2-1)
    Ycap=isqrt(V*G*G//D)+1
    a=ceil((2*G+EPS)*G-b*wmin*wmin,f)-Q
    if a<T:return
    cap=min(isqrt(U*G*G//D)+1,isqrt(a*a-T*T)+1)
    # hq = t-2z-2v. The error 2v is below one grid step.
    z0=(T-cap)//2-1
    z1=(T+cap)//2+1
    for z in range(z0,z1+1,STEP):
        Z=min(z1,z+STEP)
        y,Y=T-Z-1,T+1-z
        lo=T-2*Z-1
        hi=T+1-2*z
        q=minabs(lo,hi)
        fq=isqrt(T*T+q*q)
        o=((2*G+EPS)*G-f*(fq+Q))//b
        if o<wmin*wmin:continue
        wmax=isqrt(o)+1
        for w in range(wmin,wmax+1,STEP):
            if w*w>o:continue
            W=min(w+STEP,wmax)
            p0,p1=2*w-s-1,2*W-s+1
            p=minabs(p0,p1)
            if p*p>bound:continue
            if d==8 and isqrt(d*G*G)*q+d*p*p>2*G*G:continue
            # Interval for hY from the faithful projection.
            v=ceil((2*G+EPS)*G-b*w*w,f)-fq
            if v<Q:continue
            right=min(Ycap,isqrt(v*v-Q*Q)+1)
            left=-right
            for sign,K,J in data:
                # Complete the square at the quadratic mode.
                if N:
                    a=(K*N-J*J)*G*G-2*L*D*N*p*p
                    c=N*G*G-D*p*p
                    assert min(a,c)>=0
                    h0=isqrt(a*c//(D*N*N*G*G))+1
                    a1=min(-J*p0,-J*p1)//N
                    a2=ceil(max(-J*p0,-J*p1),N)
                else:
                    h0=isqrt(K*G*G//D)+1
                    a1=a2=0
                l,r=a1-hi-h0,a2-lo+h0
                if sign<0:l,r=-r,-l
                left=max(left,l)
                right=min(right,r)
            if left>right:continue
            I=isqrt(o-w*w)+1
            j=(s-W-I)//2-1
            k=ceil(s+1-w+I,2)
            assert min(y,z)>G//10000 and j>G//200
            Amax=min([gcd(d,2)*G*G//d]+[K*G*G//(2*L*D) for sign,K,J in data])
            assert Amax>=p*p
            use_square=(G-s-1-isqrt(Amax-p*p)-1-2*I>G//1000)
            yield z,Z,y,Y,w,W,j,k,use_square


def minabs(l,r):
    return max(0,l,-r)


def moments(t,S,offset,Hres,box):
    z,Z,y,Y,w,W,j,k,square=box
    G=GRID
    M=t.M
    s=S*G//M
    # Here j,k bound both J and k. Also 0 < a < min(1,B,C).
    amax=min(G,ceil(G*W,y),ceil(G*k,z))
    if square:amax=min(amax,ceil(G*W*W,y*y)+EPS)
    v0=y*j//Z-EPS
    v1=k+ceil(Y*k,z)+EPS
    low=max(0,ceil(v0*M-offset*G,G*M))
    high=((v1+ceil(Z*amax,G))*M-offset*G)//(G*M)
    for n in range(low,high+1):
        Gamma=offset+n*M
        if Gamma<=0:continue
        a=max(0,G*(Gamma*G//M-v1)//Z)
        A=min(amax,ceil(G*(ceil(Gamma*G,M)-v0),z))
        if a>A:continue
        h0=max(w*j//Z+w*j//Y,w*(s-W-1)//max(Y,Z))+j*a//G-EPS
        h1=min(ceil(W*k,z)+ceil(W*k,y),ceil(W*(s+1-w),min(y,z)))+ceil(2*k*A,G)+EPS
        for r in Hres:
            first=max(0,ceil(h0*M-G*r,M*G))
            last=(h1*M-G*r)//(M*G)
            for i in range(first,last+1):
                H=r+i*M
                if Gamma>=S and 4*H*t.T>=(S+Gamma)**2:continue
                if Gamma>=S and 2*t.T*W<=(S+Gamma)*y:
                    if H*y*y>=W*((S+Gamma)*y-t.T*W):continue
                yield t.T,S,Gamma,H,M


def tables(d,rows,c):
    out={}
    for t,S,Y,h,P in rows:
        H=Hlist(t,Y)
        if not H:continue
        offset=base(t,S,Y)
        seen=set()
        for box in boxes(d,h):
            c['boxes']+=1
            seen.update(moments(t,S,offset,H,box))
        for v in seen:
            out.setdefault(v,{}).setdefault((t,S,Y),set()).update(P)
    c['tuples']=len(out)
    return out


# Powers are read modulo full orders in O_K/(p).
PRIMES={5:(41,61,11,181,19),8:(17,7,97,193,257,769)}


def period(K,x,p):
    assert p in primes(1000) and K.disc%p
    y=(1,0,0,0)
    for k in range(1,2000):
        y=tuple(z%p for z in K.raw(x,y))
        if y==(1,0,0,0):return k
    raise AssertionError


def modular(d,tabs):
    rows=sorted(tabs)
    K,*U=units(d)
    # In C++ p<1000, S<10000, |trace_product|<120000000.
    # Thus trace_product * S^2 fits a signed 64-bit integer.
    inp=[(d,len(PRIMES[d]))]
    mod1=mod2=1
    for p in PRIMES[d]:
        units_p=[tuple(z*pow(16,-1,p)%p for z in u) for u in U]
        n,l,w=(period(K,u,p) for u in units_p)
        assert l==w
        inp.extend([(p,n,l)]+units_p)
        mod1,mod2=lcm(mod1,n),lcm(mod2,l)
    inp.append((len(rows),))
    for r in rows:
        assert all(0<z<10000 for z in r)
        A=sorted(set().union(*tabs[r].values()))
        assert A
        inp.append((*r,len(A),*(x for u in A for x in u)))
    text=''.join(' '.join(map(str,r))+'\n' for r in inp)
    with TemporaryDirectory() as path:
        exe=Path(path)/'quarticgeneratorunits'
        invoke([os.environ.get('CXX','c++'),'-std=c++17','-O3',
             str(Path(__file__).with_suffix('.cc')),'-o',str(exe)],check=True)
        res=invoke([str(exe)],input=text,text=True,stdout=PIPE,check=True)
    records=iter(tuple(map(int,r.split())) for r in res.stdout.splitlines())
    out={}
    for i,k in enumerate(rows):
        for orientation in (1,-1):
            j,e,n,l,c=next(records)
            assert (j,e)==(i,orientation)
            if c:
                assert (n,l)==(mod1,mod2)
                out[k,e]=[next(records) for _ in range(c)]
    assert next(records,None) is None
    return mod1,mod2,out


def valuation(v,orientation,n,l):
    K,*U=units(8)
    w=ONE
    for x,k,m in zip(U,v,(32,16,16)):
        g=ONE
        for i in range(m):g=K.mul(g,x)
        assert (n if m==32 else l)%m==0
        assert K.integral(divide(minus(g,ONE),32))
        for i in range(k%m):w=K.mul(w,x)
    u=rotate(w)
    if orientation==-1:u=conjugate(u)
    z=K.mul(w,u)
    a=plus(plus(ONE,w),plus(z,K.mul(z,conjugate(w))))
    norm=K.elementary(a)[-1]//16**4
    assert norm>0
    return min(20,valuation2(norm))


def finish(d,tabs):
    n,l,out=modular(d,tabs)
    print('Remaining modular classes',d,n,l,{k:len(x) for k,x in out.items()})
    if d==5:
        assert not out and n==l==180
        return
    special=(4,4,12,4,8)
    second=(6,6,6,2,16)
    assert set(out)==set(product([special,second],[1,-1]))
    assert n==l==384 and all(len(r)==4 for r in out.values())
    for e in (1,-1):
        for r in out[second,e]:
            assert len(r)==6
            assert valuation(r[:3],e,n,l)==8
            assert valuation(r[3:],e,n,l)==11
    P=Pair(8,2,2,1,4,8)
    for t,S,Y in tabs[special]:
        assert t.Q==0
        g=[x for b,x in zip(t.G,Y) if isinstance(b.p,Pair)]
        if t.r.pairs==(P,):
            assert t.r.rational==(8,8)
            assert [tuple(x) for x in g]==[(2,4,6,1)]
            assert sum(x.b for b,x in zip(t.G,Y) if type(b.p)==int)==2
        else:
            assert t.r.pairs==(P,P)
            assert [tuple(x) for x in g]==[(4,0,8,8)]


def run():
    if not __debug__:raise SystemExit("Enable assertions")
    for d in (5,8):
        c=Counter()
        tabs=tables(d,rows(d,c),c)
        print(d,c,flush=True)
        finish(d,tabs)


if __name__=='__main__':run()
