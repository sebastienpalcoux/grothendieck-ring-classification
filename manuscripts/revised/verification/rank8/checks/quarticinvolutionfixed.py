"""Small signed pair with an involution fixing the supplementary lengths.

The exact reductions reuse the arithmetic, indicator and constant matrices
of quarticbounded.py and quarticboundedbeta.py. No external input files.
"""
from quarticboundedbeta import (AMIN, HIGH, LIMIT, LOW, R, Candidate,
    Counter, Fr, Pair, Row, amounts, axis, axisdata, betas, bisect_left,
    bisect_right, ceil, completion, consistent, constant, gcd, group, isqrt,
    lengths, mass, merge, product, residue, selections, sf, square)
from quarticsignedrows import cap, rt, M as G
from quarticsignedratio import compatible
from quartic import conductors


def mom(table,S,B):
    (d,P,F),G,M,T,Q=table
    a=0;b=0
    for z,x in zip(G,B):
        if isinstance(z.p,Pair):
            V=z.p.V*(z.p.V+4)
            C=(M//z.p.m)*x
            a+=V*C
            b+=V*V*C
    v=residue(M,S,-a)
    if v is None or (S*v[0]**2+b)%M:return
    return v


def profiles(d):
    ys=group(d,d)
    a=list(map(mass,ys))
    for i,p in enumerate(ys):
        lo=max(i,bisect_left(a,Fr(1000-HIGH[d],1000)-a[i]))
        hi=bisect_right(a,Fr(1000-LOW[d],1000)-a[i])
        for q in ys[lo:hi]:
            if square(d,p,q):yield Row(d,(p,q),())
    for p in ys:
        g=d
        Z=1000*p.m
        lo=max(AMIN[d]*p.m,(1000-HIGH[d])*p.m-1000*p.u)
        hi=(1000-LOW[d])*p.m-1000*p.u
        assert hi>0
        for h in range(max(4,Z//hi+1),2*Z//lo+1):
            if h*lo<=2*Z<=h*hi:yield Row(d,(p,),(h,h))
            a=max(h+1,ceil(h*Z,h*hi-Z))
            b=LIMIT if h*lo<=Z else min(LIMIT,h*Z//(h*lo-Z))
            if a>b:continue
            for y in ([1,d] if d!=12 else [1]):
                k=sf(g*p.n*h*y)
                for j in range(isqrt((a-1)//k)+1,isqrt(b//k)+1):
                    yield Row(d,(p,),(h,k*j*j))


def eligible(d,c):
    for r in profiles(d):
        c['list']+=1
        v=lengths(r)
        if v is None:continue
        c['cap']+=1
        M,T=v[:2]
        a=sum((M//p.m)*p.u*p.V*(p.V+4) for p in r.pairs)
        b=sum((M//p.m)*p.u*(p.V*(p.V+4))**2 for p in r.pairs)
        w=residue(M,T,-a)
        if w is None or (T*w[0]**2+b)%M:continue
        c['mom0']+=1
        yield r,v,w


def inds(d,c):
    for r,v,w in eligible(d,c):
        for table in selections(r,v):
            c['table']+=1
            if not constant(table):continue
            ax=axisdata(table)
            if not ax:continue
            c['constant']+=1
            G,M,T,Q=table[1:]
            u=mom(table,Q,[b.c for b in G])
            if not consistent(w,u):continue
            z=merge(w,u)
            c['indicator']+=1
            yield table,z


def cores(table):
    r,G,M,T,Q=table
    w=(4,)+tuple(4//b.l for b in G)
    e=(2,)+tuple(b.l for b in G)
    a=(T,)+tuple(2*b.a*(M//b.m) for b in G)
    c=(Q,)+tuple(2*b.c*(M//b.m) for b in G)
    def dot(x,y):return sum(i*j*k for i,j,k in zip(w,x,y))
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
        else:yield S,B


def options(t,w,c):
    for S,B in cores(t):
        c['cores']+=1
        r=mom(t,S,B)
        if not consistent(w,r):continue
        c['partial']+=1
        u=next(betas(t,S,B),None)
        if u is None:continue
        c['beta']+=1
        if not completion(Candidate(t,S,0,u,())):continue
        c['completion']+=1
        yield t,S,B


def JZ(d,t,S,D):
    M=t.M
    s=S*G//M
    v=t.T*G//M
    ys=sum((4//b.l)*(x.c*(M//b.m))**2 for b,x in zip(t.G,D) if isinstance(b.p,Pair))
    Q=axisdata(t)
    A,B,C=Q[d]
    P2=min((2*G**2-rt(d)*((t.T+t.Q)*G//M-10))//((2 if d==5 else 1)*d),
           (gcd(2,d)*M**2-ys)*G**2//(d*M**2),
           (4*R**2*M**2-(max(B,C) if d%2==0 else B))*G**2//(d*(R*M)**2*(4 if d==5 else 2)))
    if P2<0:return
    J=(s-isqrt(P2)-1)//2
    Z=v*J//(2*s+2-J)-10000
    return J,Z


def bounds(ds,r):
    t,s,D,J,Z=r
    d,b,c=ds
    B,C=cap(b,Z),cap(c,Z)
    return min(B,C)>=0 and B+C>=2*J-1


def strong(ds,r):
    t,s,D,J,Z=r
    d,b,c=ds
    z=min(isqrt(gcd(g,4)*G**2//g)+3 for g in (b,c))
    T=t.T*G//t.M
    S=s*G//t.M
    if z<Z:return False
    z=min(z,T+1)
    # W ≥ J(m² + Z²)/(2 mZ) − s Z/m
    B,C=cap(b,Z),cap(c,Z)
    W=max(B,C)-J+2
    if b==c:
        W=isqrt(max(0,B*B-(J-2)**2))+1
        if b%2==0:z=min(z,(2*G**2-b*J**2)//rt(b)+50)
    return (J-10000)*(T*T+z*z)<=2*z*(W*T+(S+10000)*z)


def quadratic(d,r):
    t,s,D,J,Z=r
    M=t.M;T=t.T
    for V in range(1,570):
        if T*V%M or s*V%M:continue
        j=V*(V+4)
        b=sf(j);b=b if b%4==1 else 4*b
        if b==d:continue
        c=axis(b,d)
        w=T*isqrt(V*G*G//(V+4))//M-2
        if any(g*w*w>gcd(g,4)*G*G for g in (b,c)):continue
        yield V,(b,c)


def qtest(d,r):
    t,S,D,J,Z=r
    s=Fr(S,t.M)
    f=Fr(t.T,t.M)
    slack=Fr(1,10**7)
    for V,(b,c) in quadratic(d,r):
        base=Fr(isqrt(V*G*G//(V+4)),G)
        z=f*base-slack
        j1=Fr(J,G)
        j2=s-j1
        Bb,Bc=[Fr(cap(g,int(z*G)),G) for g in (b,c)]
        L=V*f
        assert L.denominator==1
        for n in range(1+int(V*s)):
            # Here n<s(R-1)<sV+1.
            pb=(Fr(2*n,V)-s)*base
            if abs(pb)>Bb+slack:continue
            lo=max(j1,(-pb-Bc)/2)-slack
            hi=min(j2,(Bc-pb)/2,(s-pb)/2)+slack
            if lo>hi:continue
            assert d==8 and {b,c}=={12,24} and f==s and (
                (f==Fr(1,2) and V==2) or
                (f==Fr(3,8) and V in (8,96,192)) or
                (f==Fr(5,12) and V in (12,96)))
            if f==Fr(3,8):
                assert t.r==Row(8,(Pair(8,2,2,1,4,8),),(4,8))
                assert t.M==8
                assert all(x.b==1 for x,b0 in zip(D,t.G) if type(b0.p)==int)
            # h(R-1)/L integral.
            h=9 if V==192 else (L if L<=10 else {36:9,40:10}[int(L)])
            y=isqrt(V*(V+4)//sf(b))
            assert y*y*sf(b)==V*(V+4) and h*V%(2*L)==h*y%(2*L)==0
            H=1+Fr(n*(int(L)-n)*V,int(L)**2)
            for P in range(1,ceil(H.numerator,H.denominator)):
                if f==Fr(3,8) and P%2==0:continue
                pc=P/H*(s-pb)-s
                if not lo-slack<=(-pb-pc)/2<=hi+slack:continue
                assert any(not compatible(d,c,H/P-1,m) for m in range(2,125))
            yield int(L),V


def data(d,C):
    for t,w in inds(d,C):
        for table,S,B in options(t,w,C):
            for D in betas(t,S,B):
                if all((x.trace if isinstance(b.p,Pair) else x.b)==b.l
                       for b,x in zip(t.G,D)):continue
                box=JZ(d,t,S,D)
                if box is not None:yield t,S,D,*box


def rows(d,C):
    for t,S,D,J,Z in data(d,C):
        C['rows']+=1
        if d==5 and t.M==3:
            assert t.r==Row(5,(Pair(5,5,1,1,1,3),)*2,())
            assert t.T==t.Q==1
            continue
        if d==12:
            p=Pair(12,6,1,1,2,4)
            assert 2*S==2*t.T==t.M and t.Q==0
            if t.r==Row(12,(p,p),()):
                assert D[0].trace in (6,8) and D[0].b==2
                assert 10000*J>=2442*G
            else:
                assert t.r==Row(12,(p,),(8,8))
                assert all((x.trace,x.norm)==(4,1) if isinstance(b.p,Pair)
                           else x.b==2 for b,x in zip(t.G,D))
                assert 10000*J>=1776*G
            continue
        assert J*1000>76*G and Z>4*G//100
        assert t.M<=190 and t.T<=98
        yield t,S,D,J,Z


def fields(d,L):
    for ds in conductors(350):
        if d not in ds or ds[1]==ds[2] and ds[0]!=d:continue
        fs=list(ds)
        fs.remove(d)
        k=(d,*fs)
        if any(bounds(k,r) and strong(k,r) for r in L):
            yield k


def run():
    if not __debug__:raise SystemExit("Assertions must be enabled")
    # The 45 conductors tested in quarticsignedunits.py,
    # printed by quarticsignedrows.py using the same triples.
    previous=[(5, 8, 40),
              (5, 12, 60),
              (5, 13, 65),
              (5, 15, 15),
              (5, 17, 85),
              (5, 20, 20),
              (5, 21, 105),
              (5, 24, 120),
              (5, 28, 140),
              (5, 29, 145),
              (5, 33, 165),
              (5, 35, 35),
              (5, 37, 185),
              (5, 40, 40),
              (5, 41, 205),
              (5, 44, 220),
              (5, 53, 265),
              (5, 55, 55),
              (5, 56, 280),
              (5, 57, 285),
              (5, 61, 305),
              (5, 69, 345),
              (5, 76, 380),
              (5, 88, 440),
              (5, 92, 460),
              (5, 95, 95),
              (5, 104, 520),
              (5, 115, 115),
              (5, 120, 120),
              (5, 155, 155),
              (8, 5, 40),
              (8, 12, 24),
              (8, 13, 104),
              (8, 16, 16),
              (8, 17, 136),
              (8, 21, 168),
              (8, 28, 56),
              (8, 29, 232),
              (8, 33, 264),
              (8, 37, 296),
              (8, 44, 88),
              (8, 48, 48),
              (8, 60, 120),
              (8, 76, 152),
              (8, 80, 80)]
    assert len(set(previous))==45
    for d in (5,8,12):
        C=Counter()
        L=list(rows(d,C))
        A=set(fields(d,L))
        Q=set(q for r in L for q in qtest(d,r))
        result=(C['mom0'],C['indicator'],C['rows'],len(L),len(A))
        assert result=={5:(1273,19,16,12,17),8:(101805,48,112,112,14),
                        12:(358,2,3,0,0)}[d]
        assert A<=set(previous)
        assert Q==({(1,2),(3,8),(5,12),(36,96),(40,96),(72,192)}
                   if d==8 else set())
        print("Fixed pair at",d,result,"Quadratic cases",sorted(Q),flush=True)
        print("Conductors",sorted(A),flush=True)


if __name__=="__main__":
    run()
