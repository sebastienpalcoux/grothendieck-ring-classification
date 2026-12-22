"""Rational and quadratic intrinsic dimension with quadratic lengths.

Exact arithmetic only. The routines for the quadratics, the possible
scales of alpha, and the last traces are shared with quarticplus.py.
"""
from bisect import bisect_right
from math import gcd,isqrt,prod
from fractions import Fraction as F
from collections import Counter,defaultdict
from functools import cache
from types import SimpleNamespace as NS
from quartic import conductors
from quartic_field import (ONE,Field,scale,minus,divide,fourier_num,
                           quadratic_rays)
from quarticpluslists import divs,singles,same,multiple,strip
from quarticplus import bdata,rays0,pn,extra,filter1,rational,options

Q=F
R=10**8
def fields():
 for ds in conductors(4096):
    yield ds
    if ds==(40,80,80):yield ds
def dims(d):
 for n,X,Y,r in quadratic_rays(d,10**14,1):
    if Y==0:continue
    v=r-2
    z=F(isqrt(v*R*R//(v+4)),R)
    Tmax=F(isqrt(gcd(d,4)*R*R//d)+1,R)/z
    Tmax=min(1,Tmax)
    x=Tmax*(1-z)/2
    Q=F(isqrt(gcd(d,4)*R*R//d)+1,R)
    TQ=F(isqrt(4*R*R//d)+1,R)
    err=4*x+F(2*(isqrt(int(7*x*R**2))+1),R)
    Tmin=max(F(85,1000),(1-Q-err)/2,1-TQ-err)
    Tmax=min(Tmax,(1+TQ+err)/3)
    if Tmin>Tmax:break
    yield (n,X,Y,v),Tmin,Tmax

@cache
def needed(ds,n):
 t=prod(ds)//gcd(prod(ds),n*n)
 a=1
 for p in range(2,4097):
    if t<=1:break
    if p*p>t:return a*t
    while t%p==0:
        a*=p
        for _ in range(4):
            if t%p==0:t//=p
 if t>1:a*=t
 return a

def dimension(db,dmax):
 for d,L in db.items():
    for (n,X,Y,V),t,T in (dims(d) if d else [((1,2,0,0),F(85,1000),1)]):
        M=2*X//n
        if M>dmax:continue
        low=max(int(M//T),M+1)
        high=min(int(M//t),dmax)
        if high<low: continue
        for ds,alt in L:
            req=needed(ds,n)
            if req>high:continue
            if n*n*high**4<5*prod(ds):continue
            cyc=ds[1]==ds[2]
            idx=1+ds.index(d) if d else 0
            A=(1,) if cyc else (1,2,3)
            for h in range((low+req-1)//req*req,high+1,req):
                if n*n*h**4<5*prod(ds):continue
                if V and d*M*M*V>gcd(d,4)*h*h*(V+4):continue
                yield (ds,alt,d,idx,A,n,X,Y,V,M,h)
@cache
def qcap(d,V,M,h):
 t=Q(M,h)
 if not d:return t,1
 x=Q(t,2)*(1-Q(isqrt(V*R*R//(V+4)),R))
 err=4*x+Q(2*(isqrt(int(7*x*R**2))+1),R)
 return t,min(1,Q(isqrt(4*R**2//d)+1,R)+err-t,Q(isqrt(gcd(d,4)*R**2//d)+1,R)+err)

@cache
def sols1(ds,i,M,h,V):
 d=ds[i-1]
 W={i:gcd(d,4)*h*h-d*M*M*V//(V+4)}
 C=M*V
 D=C*(V+3);F=C*(V*V+5*V+6)
 K=NS(ds=ds)
 return list(singles(K,M,h,i,C,D,F,W))+list(same(K,M,h,i,C,D,F,W))

@cache
def sols2(ds,i,j,M,h,V1,V2):
 W={l:gcd(d,4)*h*h-d*M*M*V//(V+4) for l,V in ((i,V1),(j,V2)) for d in [ds[l-1]]}
 A={l:(M*V,M*V*(V+3),M*V*(V*V+5*V+6)) for l,V in ((i,V2),(j,V1))}
 return list(multiple(NS(ds=ds),M,h,i,j,A,W))

def tables(dmax,c):
 assert dmax<=10**5
 D={d for d in range(5,2801) if d%4==1 or d%4==0 and (d//4)%4!=1}
 D={d for d in D if all((d if d%4 else d//4)%(k*k) for k in range(2,isqrt(d)+1)) and list(dims(d))}
 print('Possible conductors',sorted(D))
 dsall=defaultdict(list)
 for ds in fields():
    for d in [0]+(list(ds) if ds[1]!=ds[2] else [ds[0]]):
        if d==0 and (prod(ds)>47**4//5 or needed(ds,1)>47):continue
        if d and d not in D:continue
        dsall[d].append((ds,ds==(40,80,80) and ds==(dsall[d][-1][0] if dsall[d] else None)))
 rows=[]
 for row in dimension(dsall,dmax):
    ds,alt,d,idx,axes,n,X,Y,V,M,h=row
    c['scale']+=1
    t,Qb=qcap(d,V,M,h)
    if abs(1-2*t)>Qb:continue
    if h-M<2:continue
    items=[]
    for i in axes:
        if i==idx or M*V%h==0:
            items+=sols1(ds,i,M,h,V if i==idx else 0)
        for j in axes:
            if j<=i:continue
            if idx in (i,j) or M*V%h==0:
                items+=sols2(ds,i,j,M,h,V if i==idx else 0,V if j==idx else 0)
    if not items:continue
    c['raw']+=len(items)
    valid=[]
    for L,F0 in items:
        if any(n*(h//u.m)**2%u.v for u in L):continue
        c['norm']+=1
        if Q(2*M*M+4*sum((h//u.m*u.u)**2 for u in L)+8*sum((h//x)**2 for x in F0)-h*h,h*h)>Qb:continue
        c['cap']+=1
        P=prod(F0)*prod(u.m*u.m*u.v for u in L)
        N=n*n*h**4
        A=prod(ds[u.i-1] for u in L)
        split=bool(F0 and F0[0]==F0[1]) or len(L)==2 and L[0]==L[1]
        if not split:
            if P*N%(prod(ds)*A) or isqrt(prod(ds)*A*P)**2!=prod(ds)*A*P:continue
        elif F0:
            x=strip(prod(ds)*P*A,F0[0])
            if isqrt(x)**2!=x:continue
        c['disc']+=1
        c['disc',d]+=1
        valid.append((L,F0,(0,int(Qb*10**11)+1)))
    if valid:rows.append((row,valid))
 return rows

def up(g,n=4):
 return F(isqrt(n*R*R//g)+1,R)
def lo(g):return F(isqrt(g*R*R),R)

def pairs(row):
 ds,alt,d,idx,axes,n,X,Y,V,M,h=row
 t,Q=qcap(d,V,M,h)
 x=t/2*(1-lo(1)*F(isqrt(V*R*R//(V+4)),R))
 if d and (d%2==0 or d%8==5):
    xt=2*x+sum(up(g,gcd(g,2)) for i,g in enumerate(ds,1) if i!=idx)
    ell=lo(d)*(1+(d%2))
    TT=up(d)+4*x+F(2*(isqrt(int(7*R**2*x))+1),R)
    if xt<F(1,2) and 6*ell*(F(1,2)-xt)**2>(TT-F(1,2))*(6+ell):return
    ss=xt+F(isqrt(int((TT-max(F(1,2),1-t,3*t-1))*R*R/ell))+1,R)
    if ss<F(1,2) and (1-2*ss)**2>t:return
 return t,Q,x

def filterrows(rows):
 c=Counter();out=[]
 for row,ss in rows:
    ds,alt,d,idx,axes,n,X,Y,V,M,h=row
    A=pairs(row)
    if A is None:continue
    t,Q,x=A
    c['pass']+=1
    here=[]
    for L,F0,cap in ss:
        if d:
            z=[p for p in L if p.i==idx]
            R0=t+sum(F(p.u,p.m) for p in z)
            tiny=x+sum(F(p.u,2*p.m)*(1-F(isqrt((p.r-2)*R**2//(p.r+2)),R)) for p in z)
            r=4-2*len(z)
            X0=1-R0+2*tiny
            V0=1-R0+4*tiny-X0**2
            if 2*X0+up(d,4+2*len(z))+F(isqrt(int(max(0,V0)*7*R*R))+1,R)<2:continue
        here.append((L,F0,cap))
    if here:out.append((row,here))
 print('Dimensions before and after the trace inequalities',len(rows),len(out))
 return out

def dbin(rows):
    db=defaultdict(lambda:defaultdict(list))
    for (ds,o,d,idx,A,n,X,Y,V,M,h),ss in rows:
        w=[8*X,0,0,0]
        if d:w[idx]=8*Y*(2 if ds==(40,80,80) else 1)
        w=tuple(w)
        for L,F,cap in ss:
            db[ds,o][w,n*n,h].append((L,F,cap))
    return db

def front(K,rows,c):
 R,G=bdata(K,rows)
 arg=[]
 for (w,n,h),ss in rows.items():
    a=K.adjugate(w)
    M=a[0]//(4*n)
    norm=n*h**4
    # Tr(v/w) < h
    z=n*h**3*16//w[0]+1
    groups=defaultdict(list)
    for V,F,cap in ss:
        groups[tuple(sorted(set(v.i for v in V)))].append((V,F,cap))
    arg.append((z,w,n,h,M,a,norm,groups))
 arg.sort(key=lambda k:k[0]);R0=[16*x[0] for x in arg]
 for v,m in rays0(K,R,G,c):
    a0=v[0]
    for z,w,n,h,M,a,norm,groups in arg[bisect_right(R0,a0):]:
        if norm%(m*K.disc):continue
        y=pn(K,a,v)
        if y>=n*h:continue
        assert y>0 and y%n==0
        y//=n
        upper=min((h-1)//y,isqrt(isqrt(norm//(K.disc*m))))
        if upper<=0:continue
        c['candidates']+=1
        # denominator of Tr((g(1/W)-1/W)*translated α)
        gg=K.orbit(v)
        xy=tuple(pn(K,a,t)//n for t in gg)
        assert xy[0]==y
        for axes,ss in groups.items():
            if len(axes)==1:
                i=axes[0];j,k=[z for z in (1,2,3) if z!=i]
                g=gcd(h,xy[i]-xy[0],xy[j]-xy[k])
            else:
                i,j=axes;k=6-i-j
                g=gcd(h,xy[0]+xy[k]-xy[i]-xy[j])
            a1=h//g
            if a1>upper:continue
            c['one']+=1
            low=max(1,(h-isqrt(M*h)-1)//(2*y))
            if upper//a1<500:
                vals=(k for k in range((low+a1-1)//a1*a1,upper+1,a1) if h%k==0)
            else:
                vals=(k*a1 for k in divs(g) if low<=k*a1<=upper)
            b=K.mul(a,v)
            P=fourier_num(K,b)
            RQ=fourier_num(K,a);Z=32*n*n*h*h
            for k in vals:
                if norm%(K.disc*k**4*m) or norm<5*K.disc*k**4*m:continue
                if any(d*(x+2*f*k*k)>4*Z or d*f*k*k>gcd(d,2)*Z or d*x*Z>(2*Z-d*f*k*k)**2 for d,x,f in zip(K.ds,RQ,P)):continue
                s=k*y
                if (h-2*s)**2>M*h:continue
                if K.sign(minus(scale(v,k),ONE))>=0:continue
                if any(K.sign(minus(b,b0))>=0 for b0 in K.orbit(b)[1:]):continue
                r=K.mul(w,K.adjugate(v))
                if any(x%(m*k) for x in scale(r,h)):continue
                U=divide(scale(r,h),m*k)
                if not K.integral(U):continue
                if len(axes)==1 and xy[i]<y:continue
                c['p']+=1
                yield (w,n,h),axes,k,v,m,U,ss

def recover(rows):
    c=Counter()
    db=dbin(rows)
    end=[]
    for (ds,o),rows in sorted(db.items()):
        K=Field(ds,o)
        for r in front(K,rows,c):
            for s,t,W,V,F0 in extra(ds,o,r,c):
                (w,n,h),axes,k,v,m,D,_=r
                end.append((ds,o,w,n,h,k,v,m,D,s,t,W,V,F0))
    print('Signed mixed lengths, fields and dimensions',len(db),sum(map(len,db.values())))
    print('Quotient rays through dimensions',*(c[k] for k in ('rays','TP','candidates','one','p')))
    print('Projection and discriminant',*(c[k] for k in (1,2,3,'disc','joint')))
    print('Last pairs and rational codegrees',len(end))
    return end

def rat(F0,b,ds):
 if not F0:
    yield (0,0,0,0)
    return
 if F0[0]!=F0[1]:
    h,k=F0
    for j in range(1,int(b*h)+1):
        a=(b-F(j,h))*k
        if a.denominator>1:continue
        yield (F(j*j,h)+a*a/k,)*4
    return
 f=F0[0]; p=b*f
 assert p.denominator==1
 p=int(p)
 for n in range(1,p*p//4+1):
    g=p*p-4*n
    if isqrt(g)**2==g:
        yield (F(p*p-2*n,f),)*4
    else:
        for i,d in enumerate(ds,1):
            if not g%d and d*isqrt(g//d)**2==g:
                yield tuple(F(p*p-2*n if j in (0,i) else 2*n,f) for j in range(4))

def check(r,c):
 ds,o,w,n,h,k,v,m,D,s,t,W,V,F0=r
 K=Field(ds,o);X=scale(v,k);a=K.adjugate(w)
 y=K.mul(a,X)
 V=sorted(V,key=lambda x:x.m)
 sig=[F(pn(K,a,g),n*h) for g in K.orbit(X)]
 vals=[F(pn(K,y,g),n*h) for g in K.orbit(X)]
 for b in rational(F0,1-s):
    if b>=1-s:continue
    for x in options(V,1-s-b,ds):
        c['beta']+=1
        if any((sig[i]+b+sum((T if p.i==i else Y)/F(p.m) for p,(T,y0,N,Y,Z) in zip(V,x))).denominator>1 for i in [1,2,3]):continue
        c['tr']+=1
        if any(d*F(u,32*n*n*h*h)+sum(F(2*y0*y0,p.m*p.m*(2 if len(x)<len(V) else 1)) for p,(T,y0,N,Y,Z) in zip(V,x) if p.i==i)>gcd(d,2) for i,(d,u) in enumerate(zip(ds,fourier_num(K,y)),1)):continue
        if any((2*s-1)**2+2*(F(T,p.m)-(1-s-F(T,p.m)))**2>1 for p,(T,y0,N,Y,Z) in zip(V,x) if len(x)==len(V)):continue
        c['ord']+=1
        if len(x)<len(V):
            yield b,x,None
            continue
        for zz in rat(F0,b,ds):
            if any((vals[i]+zz[i]+sum((Z if p.i==i or i==0 else N*p.u)/F(p.m) for p,(T,y0,N,Y,Z) in zip(V,x))).denominator>1 for i in [0,1,2,3]):continue
            c['prod']+=1
            yield b,x,zz

def indicators(t,s,h,X,Y,m,P2):
    # W=(X+Y sqrt(8))/2. Dimension hW, complementary pair mW,mW'.
    n=(X*X-8*Y*Y)//4
    assert t==F(2*X,h*n)
    a=F(X,m*n)
    u=F(-16*Y,h*n); r=F(-8*Y,m*n)
    qlo=max(abs(1-2*t),6*s*s-6*s+2-t,1-4*(1-t)+(1-t)**2/(s*(1-s)))
    def cost(t,u,Q,v):
        return (t*(8*Q*Q+v*v)-2*u*Q*v)/(8*t*t-u*u)
    def parity(j,k):
        # W(j+k/sqrt(8))/2 has even constant term in Z[sqrt(2)].
        return (X*j+Y*k)%8==0 and (8*Y*j+X*k)%16==0

    for i in range(int(h*qlo),h+1):
        Q=F(i,h)
        if Q<qlo:continue
        for j in range(-2*h,2*h+1):
            if not parity(i,j):continue
            v=F(j,h)
            if abs(u)+abs(v)+8*P2>2:continue
            c=cost(t,u,Q,v)
            if c>8:continue
            for k in range(-m,m+1):
                b=F(k,m)
                if Q*Q+2*b*b+2*(1-Q-b)**2>1:continue
                for l in range(-2*m,2*m+1):
                    if not parity(k,l):continue
                    z=F(l,m)
                    if any((u+d*v)**2+2*(r+d*z)**2+16*P2>4 for d in (-1,1)):continue
                    if c+cost(a,r,b,z)+(1-Q-b)**2/(1-t-a)>8:continue
                    yield i,j,k,l

def large():
    # Endpoints for t,Q in thousandths. Tests after rescaling to 10^8.
    def sr(v):return isqrt(max(0,v))+1
    for d in (5,8,12):
        G=up(d,gcd(d,4))*R
        U=up(d)*R
        for i in range(275,570):
            t=i*(R//1000)
            if t>G+1:break
            A=sr((gcd(d,4)*R**2//d-(t-1)**2)//2)+2000
            for j in range(708):
                q=j*(R//1000)
                if q>G+26000 or t+q>U+26000:break
                if q+R//1000<max(R-2*t-2*(R//1000),2*t-R):continue
                H=q+2*t-R+3*(R//1000)
                W=R+q-2*t+R//1000
                assert 0<=H<R and 0<=W<R
                L=(2*R-H-sr(2*H*(2*R-H)))//2
                V=(W+sr(2*W*(2*R-W)))//2+1
                C=sr((4*R**2//d-(t+q-26000)**2)//2)+1800000
                assert max(L-A,(3*L-V)//4)>C
        # For other modes use H<=min(A_d,2/sqrt(d)) + 2/sqrt(d)-1,
        # improving t to .57 if necessary.
        H=U+26000+min(G+1,57*R//100)-R
        assert 2*R-H-sr(int(2*H*(2*R-H)))>59*R//100
    print('No long pair at the conductor of the dimension.')

def finish(rows):
    c=Counter()
    keep=[]
    for r in rows:
        if not filter1(r):continue
        c['pair']+=1
        for b,x,z in check(r,c):
            keep.append(r)
    print('Pair, beta, translated coefficients, Perron and products',
          *(c[k] for k in ('pair','beta','tr','ord')),len(keep))
    left=set()
    for ds,o,w,n,h,k,v,m,D,s,t,W,V,F0 in keep:
        left.add((ds,w,h,scale(v,k),s,t,tuple(sorted((p.i,p.m,p.u,p.v) for p in V)),F0))
    assert len(left)==7
    for item in sorted(left):print(item)
    a=list(indicators(F(1,2),F(3,10),40,20,7,40,F(1,50)))
    b=list(indicators(F(1,8),F(3,8),96,6,2,16,F(1,72)))
    assert (a,b)==([(10,-8,4,0),(12,-8,2,0)],[])
    print('Projected indicator choices',a,b)

def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    large()
    c=Counter()
    rows=tables(10**5,c)
    print('Scales, length lists, divisibility, scalar and discriminant',
          *(c[k] for k in ('scale','raw','norm','cap','disc')))
    rows=filterrows(rows)
    finish(recover(rows))

if __name__=='__main__':
    run()
