"""Rational supplementary lengths and an equal pair. Exact arithmetic."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, lcm

@cache
def factor(n):
    fac = Counter()
    a = 2
    while a*a <= n:
        while n % a == 0:
            n //= a
            fac[a] += 1
        a += 1 if a == 2 else 2
    if n > 1:
        fac[n] += 1
    return fac

@cache
def period(d,u,trace):
    z = {5:3,8:6,12:4}[d]
    # a+b*epsilon, starting at epsilon.
    a,b = 0,1
    i = 1
    while True:
        if trace:
            if (2*a+z*b-2)%u == 0:
                return i,0
        else:
            y = (a+{5:1,8:3,12:2}[d]*b)%u
            w = b*(2 if d==8 else 1)%u
            if w==0 and y==1:
                return (i,0) if u==2 else None
            if w==0 and y==u-1:
                return 2*i,i
        a,b = (-b)%u, (a+z*b)%u
        i += 1

def powers(d,N,T):
    tests = [(p**r,h) for k,h in ((T//gcd(T,2),False),(N//gcd(N,T),True))
             for p,r in factor(k).items()]
    classes = []
    for u,h in sorted(tests):
        r = period(d,u,h)
        if not r:
            return False
        m,b = r
        if any((b-a)%gcd(m,n) for n,a in classes):
            return False
        classes.append(r)
    return True

def conductors(Fs,N,T):
    f = Counter(Fs)
    delta = Counter()
    for h in Fs:
        delta.update(factor(h))
    # Only repeated lengths can contribute to the supplementary discriminants.
    W = {p for h,m in f.items() if m>1 for p in factor(h)}
    acc = {p for p,r in delta.items() if r%2}
    for d in (5,8,12):
        if d==5 and 1000000*T>447214*N:
            continue
        if acc-W and (d==12 or (acc^{5 if d==5 else 2})-W):
            continue
        if powers(d,N,T):
            yield d

@cache
def choices(f,m,indicator):
    if indicator and f%2:
        return [m]
    start,step = (-m*f,2) if indicator else (m,1)
    return [k for k in range(start,m*f+1,step)
            if 16*k*k+(m*f-4*k)**2<=4*m*f*f]

def shapes(choices_of_d=conductors):
    for i in range(4,10):
        for j in range(i,17):
            for k in range(j,100):
                M = i*j*k
                t = M-i*j-j*k-k*i
                if 10*t<=3*M or 100*(k*t-M)>=57*k*M:
                    continue
                Z = 4*((i*j)**2+(j*k)**2+(k*i)**2)
                for h in range(k,2000):
                    U,R = h*t-M,h*M
                    if 100*U>=57*R:
                        break
                    if 10*U<=3*R:
                        continue
                    # t+2*S-1 <= .895 or .708
                    cap = 895 if 1000*U<=448*R else 708
                    if 1000*(U*R+2*(U*U+Z*h*h+4*M*M))>(1000+cap)*R*R:
                        continue
                    Fs = (i,j,k,h)
                    N = lcm(*Fs)
                    T = N-sum(N//r for r in Fs)
                    D = tuple(choices_of_d(Fs,N,T))
                    if D:
                        f = Counter(Fs)
                        yield tuple(f),tuple(f.values()),N,T,D

def data(f,m,N,T,D,other=None):
    h = tuple(N//r for r in f)
    w = (12,)+tuple(12//u for u in m)
    def dot(z,v):
        return sum(a*x*y for a,x,y in zip(w,z,v))
    a = (T,)+tuple(2*u*j for u,j in zip(m,h))
    aa = dot(a,a)
    for K in product(*(choices(r,u,True) for r,u in zip(f,m))):
        Q = N-sum(j*y for j,y in zip(h,K))
        if Q<abs(2*T-N) or 6*N*(N+Q)<aa:
            continue
        if Q*T < (2*T-N)**2 or Q*N < 6*T*T-7*T*N+2*N*N:
            continue
        if sum(a*j*k*k for a,j,k in zip(w[1:],h,K))*T+12*Q*Q>96*N*T:
            continue
        v = (Q,)+tuple(2*j*y for j,y in zip(h,K))
        vv = dot(v,v)
        if vv>12*N*N or (12*N*N-vv)*(12*N*N-aa)<(12*N*T-dot(a,v))**2:
            continue
        if any(dot(z,z)>48*N*z[0] for z in
               [tuple(r+sign*2*x+(N if i==0 else 0) for i,(r,x) in
                      enumerate(zip(v,a))) for sign in (-1,1)]):
            continue
        dd = [d for d in D if (d!=5 or Q*1000000<=447214*N)
              and (T+Q)*1000000<={5:894428,8:707107,12:577351}[d]*N]
        if other is not None:
            lo,hi=other
            dd=[0] if lo*N<=Q<=hi*N else []
        if not dd:
            continue
        odd = [j for r,j,u in zip(f,h,m) if r%2 for _ in range(u)]
        if len(odd)==4:
            continue
        for B in product(*(choices(r,u,False) for r,u in zip(f,m))):
            S = N-sum(j*y for j,y in zip(h,B))
            if S>=T or S<=0 or (other is None and 100*S<=24*N):
                continue
            p = 4-len(odd)
            LL = (S*S+4*sum(o*o for o in odd))*p+4*(N-S-sum(odd))**2
            if 3*LL>(N+T+Q)*N*p or 2*LL>(N+T)*N*p:
                continue
            if (Q+3*N-4*T)*(p*N*N-LL)<2*p*N*(N-T)**2:
                continue
            b = (S,)+tuple(2*j*y for j,y in zip(h,B))
            e = (2,)+m
            # q/N = 4*(b/N-e/4), l/N^2 = 2*L e0.
            q = tuple(4*y-N*r for y,r in zip(b,e))
            l = tuple(2*S*y+(N-S)*(N*r-2*y) for y,r in zip(b,e))
            den = 96*N*N-dot(q,q)
            if den<0:
                continue
            for x,y,r in ((1,0,2),(0,1,2),(1,1,3)):
                u = tuple(2*N*(x*i+y*j+(N if g==0 else 0))-r*k
                          for g,(i,j,k) in enumerate(zip(a,v,l)))
                t = 24*r*N*N*u[0]-dot(u,u)
                if t<0 or t*den<dot(u,q)**2:
                    break
            else:
                for d in dd:
                    yield d,K,B,S,Q

def local(f,m,N,T,d,K,B,S,Q):
    for p in factor(N):
        if p>2 and T%p==0:
            k = p**factor(N)[p]
            if S%k or Q%k:
                return False
    if any(u>1 and b>u for b,u in zip(B,m)):
        return True
    # Now beta is constant and integral in each group.
    b = [x//u for x,u in zip(B,m)]
    for p,r in factor(N).items():
        if all(sum(u*(N//h) for h,u,y in zip(f,m,b) if (y%p==0)==j) % p**r
               for j in (False,True)):
            return False
    G = N-sum(u*y*y*(N//h) for h,u,y in zip(f,m,b))%N
    if G*T>=S*S:
        return False
    if d==8 and (16*T,16*S,16*G)==(9*N,7*N,N):
        return False
    return True

def add(U,V,a=1,b=1):
    return [[a*y+b*z for y,z in zip(r,s)] for r,s in zip(U,V)]

def psd(M):
    M = [row[:] for row in M]
    while M:
        x,*v = M[0]
        if x<0 or x==0 and any(v):
            return False
        M = [r[1:] for r in M[1:]]
        if x:
            M = [[x*k-i*j for k,j in zip(r,v)] for r,i in zip(M,v)]
    return True

def entries(f,row,lower,upper,other=None):
    n = len(f)
    ij = list(combinations(range(n),2))
    maxs = {(i,j):2*gcd(f[i],f[j]) for i,j in ij}
    mins = {t:-v for t,v in maxs.items()}
    for A in lower:
        for B in upper:
            U = add(B,A,1,-1)
            if not psd(U):
                return
            for i,j in ij:
                g = gcd(f[i],f[j])
                x = (A[i][j]+B[i][j])*g
                y = U[i][i]*U[j][j]*g*g
                # (2z-x)^2 <= y for z integer
                p = x.numerator
                q = x.denominator
                h = isqrt(y.numerator*q*q//y.denominator)
                mins[i,j] = max(mins[i,j],-((h-p)//(2*q)))
                maxs[i,j] = min(maxs[i,j],(h+p)//(2*q))
                if mins[i,j]>maxs[i,j]:
                    return
    vals=[]
    for i,j in ij:
        g = gcd(f[i],f[j])
        vals.append([F(k,g) for k in range(mins[i,j],maxs[i,j]+1)
                     if other is None or not (f[i]%2 or f[j]%2)
                     or F(k,g)==other[i][j]])
    for x in product(*vals):
        M = [[t if i==j else 0 for j in range(n)] for i,t in enumerate(row)]
        for (i,j),z in zip(ij,x):
            M[i][j]=M[j][i]=z
            M[i][i]-=z
            M[j][j]-=z
        if all(psd(add(M,L,1,-1)) for L in lower) and all(
                psd(add(U,M,1,-1)) for U in upper):
            yield M

def matrix(f,m,N,T,d,K,B,S,Q):
    a = [F(2*u,r) for u,r in zip(m,f)]
    v = [F(2*w,r) for w,r in zip(K,f)]
    b = [F(2*w,r) for w,r in zip(B,f)]
    c = [F(u,2)-y for u,y in zip(m,b)]
    s,t,q = F(S,N),F(T,N),F(Q,N)
    n = len(f)
    rows = []
    for r,h,k in ((-1,0,0),(0,-1,0),(1,0,2),(0,1,2),(1,1,3),(2,1,0),(-2,1,0)):
        g = 1+r*t+h*q-k*(s*s+(1-s)**2)
        w = [r*x+h*y-k*(s*z+(1-s)*u) for x,y,z,u in zip(a,v,b,c)]
        if g<0 or g==0 and any(w):
            return False
        L = [[k*(b[i]*b[j]+c[i]*c[j])+(w[i]*w[j]/g if g else 0)-
             (m[i] if i==j else 0) for j in range(n)] for i in range(n)]
        rows.append((r,h,L))
    # Eliminate A. Each row is r A + h V >= L.
    checks = [(h,L) for r,h,L in rows if not r]
    for r,h,L in rows:
        for p,q,M in rows:
            if r>0>p:
                checks.append((r*q-p*h,add(M,L,r,-p)))
    lo,hi = [],[]
    for h,L in checks:
        if h:
            (lo if h>0 else hi).append([[F(x,h) for x in row] for row in L])
        elif not psd([[-x for x in row] for row in L]):
            return False
    for V in entries(f,[u-2*z for u,z in zip(m,v)],lo,hi):
        lower,upper = [],[]
        for r,h,L in rows:
            if r:
                (lower if r>0 else upper).append(add(L,V,F(1,r),F(-h,r)))
        for A in entries(f,[u-2*z for u,z in zip(m,a)],lower,upper,V):
            return True
    return False

def run():
    c = Counter()
    out = []
    for f,m,N,T,D in shapes():
        c['shapes']+=1
        for d,K,B,S,Q in data(f,m,N,T,D):
            c['moments']+=1
            if local(f,m,N,T,d,K,B,S,Q):
                c['local']+=1
                if matrix(f,m,N,T,d,K,B,S,Q):
                    c['projected']+=1
                    out.append((f,m,d,K,B))
    print('Equal signed pair',tuple(c[k] for k in ('shapes','moments','local','projected')))
    for row in out:
        print(row)
    assert len(out)==11


if __name__=='__main__':
    run()
