"""Small moving pair. Run this file for the supplementary lists and
the unit equations. Uses integer arithmetic and exact fractions.
Run quarticinvolutionheight.py separately for the height estimate.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm
from quarticbounded import Pair, powers, two_order
from quarticboundedbeta import contributions, values
from quarticinvolutionlists import field, run as lists, unit
from quarticinvolutionheight import FIELDS

D=10**12


def blocks(t,h):
    for i,b in enumerate(t.G):
        p=b.p
        if isinstance(p,Pair) and p.g==h:
            yield i,4//b.l,(b.l//2)*(h*p.Y//p.n)*(t.M//b.m),b.y*(t.M//b.m)


def reciprocal(t,h):
    # Upper bound on M^2 times the squared coefficient at h, times h.
    return gcd(h,4)*t.M**2-sum(r*x*x for i,r,x,y in blocks(t,h))


def products(t,Y):
    # Allowed positive residues of M H modulo M.
    d=t.r.d
    M=t.M
    C={0}
    for b,x in zip(t.G,Y):
        h=contributions(d,field(t.r)[1:],x,b)
        C={(y+z*(M//b.m))%M for z in h for y in C}
    return {M-y for y in C}


def gamma(t,S,Y):
    # M Gamma minus a nonnegative multiple of M.
    z=sum((b.p.V*x.b+b.p.u*b.p.Y*x.c)*(t.M//b.m)
          for b,x in zip(t.G,Y) if isinstance(b.p,Pair) and b.p.g!=t.r.d)
    assert z%2==0
    return S-z//2


def geometry(t):
    d,g,k=field(t.r)
    T=t.T;M=t.M
    # Strict lower bound on D*4yz*M^2, allowing x<=10^(-20).
    low=max(4*M*(1000*T-M)*10**6-100,
            D*T*T-min(D*reciprocal(t,h)//h for h in (g,k))-100)
    assert low>0
    w=sum((M//p.m)*p.u*p.V for p in t.r.pairs if p.g!=d)
    return low,w


def exceptional(t,S,Y,start,low,w):
    M=t.M;T=t.T
    if start>=S:return
    G=start%M
    if not 0<G<S:return
    C=products(t,Y)
    if G%T==0 and T*(S-G)%G==0 and (T*(S-G)//G+w)%M==0:
        if (G*G//T-1)%M+1 in C:
            yield 1,G//T,F(S-G,G)
    if G*(S+G)%(2*T)==0 and 2*T*(S-G)%G==0 and (2*T*(S-G)//G+w)%M==0:
        if (G*(S+G)//(2*T)-1)%M+1 in C:
            yield 2,F(G,2*T),F(2*(S-G),G)
    for P in range(G*G//(T*T)+1,D*G*G//low+1):
        if (P*T-1)%M+1 in C:
            yield 3,P,F(S-G,G)


@cache
def pell(h,m):
    # Ordered pairs of coefficients of twice the powers of epsilon_h.
    X,Y,_=unit(h)
    a,b=1,0
    out=[]
    while True:
        out.append(((2*a+b*X)%m,b*Y%m))
        a,b=-b%m,(a+b*X)%m
        if a==1 and b==0:return tuple(out)


def constant_product(z,m):
    K,kind,P,r,t,s=z
    d,g,k=K
    delta=isqrt(d*g*k)
    sigma=s/(r+1)
    n=lcm(t.denominator,s.denominator,sigma.denominator)
    T=int(t*n);S=int(s*n);G=int(sigma*n)
    for c,y in set(pell(g,m)):
        for e,h in set(pell(k,m)):
            if ((G*(c+e)+2*(S+G))**2-4*P*T*T*(c+2)*(e+2))%m:continue
            a=(G*c*e-4*S)%m
            b=-G*delta*y*h%m
            if any((a*(x+2)+b*j)%m==0 for x,j in pell(d,m)):return True
    return False


def quotient(z):
    # Simultaneous exponent progressions for L/t.
    K,kind,P,r,t,s=z
    delta=isqrt(K[0]*K[1]*K[2])
    u,v=r.numerator,r.denominator
    old=[(0,0,0)];mod=(1,1,1)
    for p in (3,5,31,11,41,7,19,17,13,29,71,151,43,23,241):
        A,B,C=(pell(g,p) for g in K)
        l=tuple(lcm(h,len(Y)) for h,Y in zip(mod,(A,B,C)))
        new=[]
        for i in old:
            lifts=[range(j,w,h) for j,w,h in zip(i,l,mod)]
            for j,k,h in product(*lifts):
                a,b=A[j%len(A)]
                c,y=B[k%len(B)]
                e,f=C[h%len(C)]
                num=2*(v*((c*c-2)*(e*e-2)-4)-u*(4+c*e))
                num+=(c+e)*((v*c*e-2*u-4*v)*a-v*delta*b*y*f)
                if num%p==0:new.append((j,k,h))
        if not new:return p
        old=new;mod=l
    raise AssertionError(z)


def options(t):
    """Possible conductors b and V when the ratio is quadratic."""
    d,g,k=field(t.r)
    T=t.T;M=t.M
    A=sum((M//p.m)*p.u*p.V for p in t.r.pairs if p.g!=d)
    C=sum((M//b.m)*b.c*b.p.V for b in t.G if isinstance(b.p,Pair) and b.p.g!=d)
    for b in (g,k):
        X=unit(b)[0]
        a,r=2,X
        while r<572:
            V=r-2
            a,r=r,X*r-a
            if (T*V+A)%M or (t.Q*V+C)%M:continue
            if any(p>2 and (V+4)%p and not two_order(unit(d)[0],p)
                   for p,w in powers(T)):continue
            # The moduli at g,k differ from t sigma by at most 2x.
            if any(h*T*T*V>(V+4)*reciprocal(t,h)+1 for h in (g,k)):continue
            yield b,V


def projection(t,h,Y,sigma):
    # Upper bound on D M |P_h|. sigma is rounded down in units of 1/D.
    M=t.M
    A=[(r,x,y,Y[i].c*(M//t.G[i].m)) for i,r,x,y in blocks(t,h)]
    N=gcd(h,2)*M*M-sum(r*z*z for r,x,y,z in A)
    if N<0:return -1
    B=N*D*D//h
    L=1 if h%2==0 else 2
    for sign in ([1,-1] if h%2==0 else [1]):
        K=4*M*M-sum(r*(-x+sign*y)**2 for r,x,y,z in A)
        J=sum(r*(-x+sign*y)*z for r,x,y,z in A)
        if N==0 and J:return -1
        n=N or 1
        B=min(B,(K*n-J*J)*D*D//(n*2*L*h))
    if h==t.r.d or h%2==0:
        z=(t.T+t.Q)*D if h==t.r.d else t.T*sigma
        z-=10000*M  # 10^-8 on the unscaled coefficient
        assert z>0
        B=min(B,(2*M*M*D*D-isqrt(h*D*D)*M*z)//(h*L))
    return isqrt(B)+1 if B>=0 else -1


def quadratic(t,S,Y,W,start,b,V):
    K=field(t.r);d=K[0]
    c=next(j for j in K[1:] if j!=b)
    M=t.M;T=t.T
    Z=sum((M//r.m)*r.p.V*x.b for r,x in zip(t.G,Y)
          if isinstance(r.p,Pair) and r.p.g!=d)
    if (S*V+Z)%M:return
    if any(((V*(V+4) if h==b else 0)-W[h][0])%W[h][1] for h in K[1:]):return
    sigma=isqrt(V*D*D//(V+4))
    a,p,q=[projection(t,h,Y,sigma) for h in (d,b,c)]
    if min(a,p,q)<0:return
    j=max(start,1,S+(S*sigma-p)*V//(2*sigma))
    k=S+(S*sigma+p)*V//(2*sigma)
    L=isqrt(V*(V+4)*D*D)
    eps=10000*M
    for G in range(j+(start-j)%M,k+1,M):
        N=G-S
        pb=(2*N-S*V)*sigma//V
        lo=max(-S*D,-q,-S*D-pb-a-eps)
        hi=min(S*D,q,-S*D-pb+a+eps,-pb-M*D//25+eps)
        if hi<lo:continue
        # T^2 V H_*.
        Z=S*S*V+N*S*V-N*N
        if Z<=0:continue
        # 2 D T V b_* rounded down, 2D(1+1/R) rounded down.
        x=(2*S+N)*V*D+N*(L+(N<0))
        y=(4+V)*D-L-1
        if x<=0:continue
        bottom=max(0,S*D+lo-eps)*x*y
        for r in products(t,Y):
            for H in range(r,(Z-1)//(T*V)+1,M):
                if 8*D**3*T*V*H<bottom:continue
                # If P=P_* test P_d,P_c as well.
                pc=(S*D-pb)*H*T*V//Z-S*D
                ok=lo-eps<=pc<=hi+eps
                yield (K,b,V,T,S,G,H,M),ok


def same_trace(d,c,r,m):
    a,b=r.numerator,r.denominator
    L={(x+2)*a%m for x,y in pell(d,m)}
    return any((x-2)*b%m in L for x,y in pell(c,m))


def norm_test(z,ok):
    K,b,V,T,S,G,H,M=z
    d=K[0];N=G-S
    Y=isqrt(V*(V+4)//b)
    assert Y*Y*b==V*(V+4)
    P=F(H,T)
    h=lcm(P.denominator,T*V//gcd(T*V,N*Y),
          2*T*V//gcd(2*T*V,2*S*V+N*(V-Y*(b%2))))
    lam=F(T,M)*10**20-1
    assert 128*h**4*P<lam*F(T,M)**2,z
    assert 4*P.denominator**2*h**8*P**6<lam,z
    if H%T:return 0
    if not ok:return 1
    r=F(S*S*V+N*S*V-N*N,H*T*V)-1
    c=next(q for q in K if q!=b and q!=d)
    for m in range(2,501):
        if not same_trace(d,c,r,m):return m
    raise AssertionError(z)


def collect(rows):
    Q={};exceptions=set();count=Counter()
    keys=set()
    for t,n,L in rows:
        K=field(t.r)
        key=K[0],*sorted(K[1:])
        assert key in FIELDS
        keys.add(key)
        xy,w=geometry(t)
        A=list(options(t))
        for S,B,W in L:
            Y=[values(0,b.p,b.l,x,False) for b,x in zip(t.G,B)]
            for y in product(*Y):
                count['evaluations']+=1
                base=gamma(t,S,y)
                for kind,P,r in exceptional(t,S,y,base,xy,w):
                    exceptions.add((K,kind,P,r,F(t.T,t.M),F(S,t.M)))
                for b,V in A:
                    for z,ok in quadratic(t,S,y,W,base,b,V):
                        Q[z]=Q.get(z,False) or ok
    print('Fields',sorted(keys))
    print(count,'quadratic tuples',len(Q))
    print('Exceptional tuples by type',Counter(z[1] for z in exceptions))
    return Q,exceptions


def check(rows):
    Q,exceptions=collect(rows)
    print('Quadratic ratio: fraction (0), projection (1), trace modulus',
          Counter(norm_test(z,ok) for z,ok in Q.items()))
    cnt=Counter()
    for z in sorted(exceptions):
        if z[1]==3:
            for m in range(2,101):
                if not constant_product(z,m):
                    cnt[m]+=1
                    break
            else:raise AssertionError(z)
    print('Constant product: final modulus',cnt)
    print('Other types: last prime',Counter(quotient(z) for z in exceptions if z[1]!=3))


def run():
    if not __debug__:raise SystemExit('Enable assertions')
    check(lists())

if __name__=='__main__':run()
