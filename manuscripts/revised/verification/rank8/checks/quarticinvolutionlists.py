"""Bounded signed supplementary lengths at a moving involution.

Use quarticinvolutionratios.py for this stage and the quotient equations.
The independent height bound uses quarticinvolutionheight.py.
"""
from quarticbounded import (AMIN, BASE, HIGH, LIMIT, LOW, R, Counter, Fr,
    Pair, Row, Table, axes, axis, axisdata, bisect_left, bisect_right,
    bounds, cache, ceil, constant, gcd, group, integer_indicators, isqrt,
    lcm, lengths, mass, pair_indicators, powers, product, residue,
    sf, valuation2)
from quarticboundedbeta import merge
from quartic_field import positive_pell
from quarticgeneratormatrix import af, constantforms, matrix, opts


@cache
def unit(g):
    """Trace, radical coefficient and primitive square class of epsilon."""
    a,b=next(positive_pell(g,10**(2*g)))
    assert a*a-g*b*b==4
    # The squarefree part of a+2 divides the conductor.
    for n in range(1,g+1):
        if g%n==0 and sf(n)==n and (a+2)%n==0:
            if n*isqrt((a+2)//n)**2==a+2:
                assert n>1
                return a,b,n
    raise AssertionError


@cache
def field(row):
    d=row.d
    g=next(p.g for p in row.pairs if p.g!=d)
    return d,g,axis(d,g)


@cache
def group_at(d,g):
    return tuple(p for p in group(d,g,False) if p.m*p.m*p.n%g==0)


def profiles(d,g):
    # Choose the largest moved conductor g occurring in the supplement.
    k=axis(d,g)
    norms=(1,2) if d==8 and unit(g)[2]==unit(k)[2]==2 else (1,)
    for p in group_at(d,g):
        for h in (d,g,k):
            if h!=d and h>g:continue
            L=group_at(d,h)
            a=bisect_left(L,Fr(1000-HIGH[d],1000)-mass(p),key=mass)
            b=bisect_right(L,Fr(1000-LOW[d],1000)-mass(p),key=mass)
            for q in L[a:b]:
                if g==h and p>q:continue
                for n in norms:
                    if p==q or sf(g*p.n*h*q.n)==n:
                        yield Row(d,(p,q),()),n
        Z=1000*p.m
        lo=max(AMIN[d]*p.m,(1000-HIGH[d])*p.m-1000*p.u)
        hi=(1000-LOW[d])*p.m-1000*p.u
        if hi<lo:continue
        for h in range(max(4,Z//hi+1),2*Z//lo+1):
            if h*lo<=2*Z<=h*hi:
                for n in norms:yield Row(d,(p,),(h,h)),n
            a=max(h+1,ceil(h*Z,h*hi-Z))
            b=LIMIT if h*lo<=Z else min(LIMIT,h*Z//(h*lo-Z))
            if a>b:continue
            for n in norms:
                z=sf(g*p.n*h*n)
                for j in range(isqrt((a-1)//z)+1,isqrt(b//z)+1):
                    yield Row(d,(p,),(h,z*j*j)),n


@cache
def odd(p,d,g):
    # Odd multiplicities away from the ramified primes, grouped by
    # conductor and V. Symmetric difference combines two pairs.
    return frozenset((q,p.g,p.V%q) for q,m in powers(p.m)
                     if 2*d*g%q and p.V*(p.V+4)%q and isqrt(m)**2!=m)


def moments(K,n,M,S,groups,previous=None):
    # groups holds each length parameter and M times its mass in this column.
    out={}
    for g in K:
        a=b=0
        for p,c in groups:
            if isinstance(p,Pair) and p.g==g:
                f=p.V*(p.V+4)
                a+=c*f
                b+=c*f*f
        z=residue(M,S,-a)
        if z is None or (S*z[0]**2+b)%M:return
        if previous is not None:
            z=merge(z,previous[g])
            if z is None:return
        q=unit(g)[0]
        if (z[0]-(q-2 if n>1 else 0))%gcd(z[1],q*q-4):return
        out[g]=z
    return out


def next_column(t,n,S,B,W):
    groups=tuple((b.p,x*(t.M//b.m)) for b,x in zip(t.G,B))
    return moments(field(t.r),n,t.M,S,groups,W)


# As in quarticbounded.selections, without the congruence requiring jE=E.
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


@cache
def order(p,x):
    assert x>0
    i=0
    while x%p==0:i+=1;x//=p
    return i


def valuation(p,f):
    if isinstance(f,Pair):return 2*order(p,f.m)+order(p,f.n)
    return 2*order(p,f)


def local(t,p,h):
    """h is the full p-part of M."""
    v={}
    for b in t.G:
        f=b.p
        if isinstance(f,Pair) and f.V%p:key=(f.g,f.V%p)
        else:key=(0,0)
        r=0
        if isinstance(f,Pair):
            r=f.V*b.c+f.u*f.Y*b.y
            assert r%2==0
        v[key]=[a+z*(t.M//b.m) for a,z in
                zip(v.get(key,[0]*3),(b.a,b.c,r//2))]
    bad=[j for j,r in v.items() if any(y%h for y in r)]
    if len(bad)>1:return False
    if bad and p!=2 and (bad[0][1]+4)%p:
        if 2*(order(p,t.M)-order(p,t.T))<max(
                valuation(p,b.p) for b in t.G):return False
    return True


def repeated(t,n):
    h=t.r.rational[0]
    f=t.r.pairs[0]
    K=field(t.r)
    c=next(b.c for b in t.G if b.p==h)
    # x=1 includes two rational characters.
    a=sf(n*f.g*f.n)
    for x in (a,-a):
        D=a if x%4==1 else 4*a
        if h*h%D:continue
        if x<0 and (h%D or isqrt(h//D)**2!=h//D):continue
        if h%4==2 and c!=2:
            if D%2==0:continue
            if x==1 and any(j%8==5 for j in K) and f.g%8!=1:continue
        return True
    return False


def mass_test(t,B):
    a=sum(b.a*(t.M//b.m) for b in B)
    c=sum(b.c*(t.M//b.m) for b in B)
    return a==c and a%(t.M&-t.M)==0


def dyadic(t):
    """Two distinct rational lengths. Return (common, same at the two)."""
    if any(j%8==1 for j in field(t.r)):return False,False
    B=t.G
    unions=[tuple(b.p for b in J) for H in product((0,1),repeat=len(B))
            if any(H) and mass_test(t,J:=[b for b,k in zip(B,H) if k])]
    h,k=t.r.rational
    return not unions, all((h in U)==(k in U) for U in unions)


def partners(t):
    f=t.r.pairs[0]
    a,b=t.r.rational
    K=field(t.r)
    if any(j%8==5 for j in K):
        for h,r in ((a,b),(b,a)):
            if h%4!=2:continue
            if r%4==2 and mass_test(t,[z for z in t.G if type(z.p)==int]):continue
            if f.g%8==1 and f.m%4==2:continue
            if f.g%2==0 and valuation(2,f)==1+valuation2(f.g):continue
            return False
    for h in (a,b):
        if h in (5,7) and any(pow(j,(h-1)//2,h)==h-1 for j in K):
            return False
    return True


def cells(t,n):
    H=t.r.rational
    if not H:return list(matrix(t)),False
    if H[0]==H[1]:
        return (list(matrix(t)) if repeated(t,n) else []),False
    if not partners(t):return [],False
    common,same=dyadic(t)
    if common and any(h%4 for h in H):return [],False
    if same:
        a,b=[next(r.c for r in t.G if r.p==h) for h in H]
        if (sum(H)-2*(a-b))%8:return [],False
    out=[]
    for u in matrix(t):
        _,A,_=af(t,u)
        for i,z in enumerate(t.G):
            h=z.p
            if type(h)!=int:continue
            if h in (5,7) and A[i][i] not in ((h-2)*(t.M//h),(h-1)*(t.M//h)):break
        else:out.append(u)
    return out,same


def divide(x,y):
    q,r=divmod(x,y)
    assert not r
    return q


def schur(H,c,M,k):
    """Test M H >= c v v^t for variable v, equal to one or two
    copies of a k-vector. Store its quadratic form and null tests.
    """
    V=[[int(i%k==j) for j in range(k)] for i in range(len(H))]
    terms=[];zero=[];p=1
    while H:
        d=H[0][0]
        q=V[0]
        if d==0:
            assert not any(H[0])
            zero.append(q)
            V=V[1:]
            H=[r[1:] for r in H[1:]]
            continue
        assert d>0
        terms.append((q,p*d))
        V=[[divide(d*x-r[0]*y,p) for x,y in zip(v,q)] for r,v in zip(H[1:],V[1:])]
        H=[[divide(d*x-r[0]*y,p) for x,y in zip(r[1:],H[0][1:])] for r in H[1:]]
        p=d
    J=lcm(*(p for a,p in terms))
    T=[sum(a[i]*a[j]*(J//p) for a,p in terms)*(2 if i!=j else 1)
       for i in range(k) for j in range(i+1)]
    r=M*J//c
    g=gcd(r,*T) or 1
    return tuple(zero),tuple(x//g for x in T),r//g


def good(L,v):
    a=tuple(x*y for i,x in enumerate(v) for y in v[:i+1])
    for Z,T,p in L:
        if sum(x*y for x,y in zip(T,a))>p:return False
        if any(sum(x*y for x,y in zip(q,v)) for q in Z):return False
    return True


def amounts(t,C,same,cap):
    M=t.M;G=t.G;K=len(G);seen=set()
    inds=[i for i,b in enumerate(G) if type(b.p)==int]
    for u in C:
        L=constantforms(t,u)
        if not L:continue
        D=None
        choices=[]
        for i,b in enumerate(G):
            h=min(M*H[i][i]//c for H,c in L)
            choices.append([(x,w) for x in opts(b) if (w:=8*x*(M//b.m)-M*b.l)**2<=h])
        for Y in product(*choices):
            B,v=zip(*Y)
            if B in seen:continue
            if same and (B[inds[0]]-B[inds[1]])%2:continue
            S=M-sum(x*(M//b.m) for x,b in zip(B,G))
            if 100*S<=24*M or S*10**8>cap:continue
            if 3*(S*S+(M-S)**2)>M*(M+t.Q+t.T):continue
            if D is None:D=[schur(H,c,M,K) for H,c in L]
            if good(D,v):
                seen.add(B)
                yield S,B


@cache
def summed(t,n):
    # Varying the anti-coordinates of the indicator does not change
    # the constant matrices or their tests.
    C,same=cells(t,n)
    if not C:return
    cap=total_cap(t)
    return list(amounts(t,C,same,cap))


def total_cap(t):
    # Upper bound on 10^8 M s by the sum of the three projected bounds.
    D=10**8
    M=t.M
    a=M
    for h in field(t.r):
        z=gcd(h,2)*M*M*D*D
        if h%2==0:
            u=sum((4//b.l)*(b.l//2*(h*b.p.Y//b.p.n)*(M//b.m))**2
                  for b in t.G if isinstance(b.p,Pair) and b.p.g==h)
            z=min(z,(4*M*M-u)*D*D//2)
        if h==t.r.d:
            b=2*D*D*M*M-isqrt(h*D*D)*M*((t.T+t.Q)*D-M)
            z=min(z,b//(2 if h==5 else 1))
        if z<0:return 0
        a+=isqrt(z//h)+1
    return a


def lists(d,g,count):
    for r,n in profiles(d,g):
        count['lists']+=1
        par=set()
        for p in r.pairs:par.symmetric_difference_update(odd(p,d,g))
        if par:continue
        dat=lengths(r)
        if dat is None:continue
        M,T=dat[:2]
        w=moments(field(r),n,M,T,tuple((p,p.u*(M//p.m)) for p in r.pairs))
        if w is None:continue
        count['lengths']+=1
        for t in selections(r,dat):
            if not constant(t) or not axisdata(t):continue
            a=next_column(t,n,t.Q,[b.c for b in t.G],w)
            if a is None:continue
            if any(not local(t,p,h) for p,h in powers(M)):continue
            count['indicators']+=1
            core=t._replace(G=tuple(b._replace(cost=0,y=0) for b in t.G))
            sums=summed(core,n)
            if sums is None:continue
            count['tables']+=1
            rows=[]
            for S,B in sums:
                z=next_column(t,n,S,B,a)
                if z is not None:rows.append((S,B,z))
            if rows:
                count['kept']+=1
                count['sums']+=len(rows)
                yield t,n,rows


def run():
    out=[]
    for d in (5,8,12):
        bounds(d)
        c=Counter()
        for g in axes():
            if g!=d and group_at(d,g):
                out.extend(lists(d,g,c))
        print(d,c,flush=True)
    print('Fields and tables',Counter((field(t.r),n) for t,n,w in out))
    print('Maximum M',max(t.M for t,n,w in out))
    assert all(n==1 and t.M<=10000 for t,n,w in out)
    return out


if __name__=='__main__':run()
