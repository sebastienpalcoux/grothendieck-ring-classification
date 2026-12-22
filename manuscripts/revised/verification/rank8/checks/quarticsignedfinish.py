"""Completing the case of rational complementary signed lengths."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm, prod
from quartic import conductors
from quartic_field import Field, ONE, scale, minus, fourier_num, rays
from quarticsignedfinite import tables
from quarticsignedsame import choices, data, matrix
from quarticsignedrows import residues

@cache
def completion(f,m,N,T,K,B,S,Q):
    return matrix(f,m,N,T,0,K,B,S,Q)

def project(row,lo,hi):
    ds,w,n,M,h,N,r,fs=row
    z=Counter(fs)
    f,m=tuple(z),tuple(z.values())
    y=lcm(*fs)
    assert M*y%h==0
    L=M*y//h
    if f[-1]>2000:
        assert m[-1]==1 and f[-2]<100
        for guess in product(*(choices(g,l,True) for g,l in zip(f[:-1],m[:-1]))):
            if sum(F((k+2*l)**2,l*g*g) for k,l,g in zip(guess,m,f))>1:
                continue
            q=1-sum(F(k,g) for k,g in zip(guess,f))
            assert max(lo-q,q-hi,0)**2*f[-1]>8
        return
    for _,K,B,S,Q in data(f,m,y,L,(),(lo,hi)):
        if not residues(f,m,y,B):
            continue
        if completion(f,m,y,L,K,B,S,Q):
            yield y,L,K,B,S,Q

def high(row,col):
    d,_,m,M,h,_,X,fs=row
    N,T,K,B,S,Q=col
    assert X>=10**5
    # Eliminations by the arguments for an equal small pair.
    if d==5:
        assert fs==(4,8,8,16) and B==(1,2,3)
        return
    assert d==8
    if fs==(6,6,6,36):
        assert K[0]==4 and K[1]!=-2
    elif fs==(8,8,8,16):
        assert B in ((3,3),(4,1),(4,2))
    else:
        assert fs==(8,8,10,10) and B in ((2,3),(2,4),(3,2))

@cache
def collect():
    out=[]
    for records,_ in tables()[1:]:
        active=[]
        for row,lo,hi in records:
            columns=list(project(row,lo,hi))
            if columns:
                active.append((row,columns))
        print('Remaining length lists and columns',len(active),sum(len(s) for _,s in active))
        out.append(active)
    return out

def build(full,double):
    U=defaultdict(lambda:defaultdict(lambda:defaultdict(set)))
    for ((ds,alt),w,n,M,h,_,r,fs),cols in full:
        for N,T,K,B,S,Q in cols:
            U[ds,alt][w,n,h][F(S,N)].add((fs,B))
    short=defaultdict(list)
    for row,cols in double:
        d,_,m,M,h,_,X,fs=row
        if X>=10**5:
            for col in cols:
                high(row,col)
        else:
            short[d].append((row,cols))
    for ds in conductors(4096):
        for d in (ds[:1] if ds[1]==ds[2] else ds):
            for row,cols in short.get(d,()):
                _,(b,j),m,M,h,_,X,fs=row
                if m*m*h**4%prod(ds):
                    continue
                assert ds[:2] not in ((40,80),(65,65))
                w=[b*8,0,0,0]
                w[1+ds.index(d)]=8*j
                for N,T,K,B,S,Q in cols:
                    U[ds,False][tuple(w),m*m,h][F(S,N)].add((fs,B))
    return U

def find(K,rows,c):
    R=max(n*h**3*16//w[0]+1 for w,n,h in rows)
    P=R*R
    args={key:(K.adjugate(key[0]),L) for key,L in rows.items()}
    for t,z in rays(K,P,P,P):
        c['rays']+=1
        if any(K.sign(minus(t,g))<=0 for g in K.orbit(t)[1:]):
            continue
        for U in K.orbit(t)[1:]:
            if K.sign(minus(U,ONE))>=0 or any(K.sign(minus(g,U))<=0 for g in K.orbit(U)[1:]):
                continue
            c['roots']+=1
            for (w,n,h),(a,L) in args.items():
                if n*h**4%(z*K.disc):
                    continue
                l=K.mul(U,a)[0]
                for S in L:
                    top=S.numerator*n*h*4
                    if top%(l*S.denominator):
                        continue
                    k=top//(l*S.denominator)
                    if n*h**4%(z*k**4*K.disc):
                        continue
                    A=scale(U,k)
                    if K.sign(minus(A,ONE))>=0:
                        continue
                    c['s']+=1
                    orb=K.orbit(a)[1:]
                    if any((K.mul(A,b)[0]-k*l)%(4*n*h) for b in orb):
                        continue
                    c['n']+=1
                    if any((K.mul(x,b)[0]-K.mul(x,a)[0])%(4*n*h)
                           for x in (K.mul(A,g) for g in K.orbit(A)) for b in orb):
                        continue
                    c['prod']+=1
                    b=K.mul(A,a)
                    p=fourier_num(K,b)
                    f=fourier_num(K,a)
                    v=32*n*n*h*h
                    if any(d*y>v*gcd(d,2) or d*(x+2*y)>4*v
                           or d*x*v>(2*v-d*y)**2 for d,x,y in zip(K.ds,f,p)):
                        continue
                    c['proj']+=1
                    yield w,n,h,S,A,b,L[S]

def sums(K,i,fs,B):
    # Residues of the complementary part of tau(X_0 X_i) modulo 1.
    z=Counter(fs)
    r={0}
    for f,m,v in zip(z,z.values(),B):
        if m==1 or m==v:
            opts=[F(v*v,m*f)]
        else:
            assert m<=3
            opts=[]
            for y in (range(1,v-1) if m==3 else (0,)):
                u=v-y
                for l in range(1,u):
                    opts.append(F(y*y+l*l+(u-l)**2,f))
                for norm in range(1,(u*u-1)//4+1):
                    diff=u*u-4*norm
                    if isqrt(diff)**2==diff:
                        continue
                    for j in K.axes:
                        d=K.ds[j-1]
                        if isqrt(d*diff)**2==d*diff:
                            opts.append(F(y*y+(u*u-2*norm if j==i else 2*norm),f))
        r={(a+b)%1 for a in r for b in opts}
    return r

def finish():
    c=Counter()
    left=set()
    cases=build(*collect())
    for (ds,alt),rows in cases.items():
        K=Field(ds,alt)
        for w,n,h,S,A,b,groups in find(K,rows,c):
            assert len(set(K.orbit(w)))==2
            i=next(j for j in K.axes if w[j])
            H=F(K.mul(b,K.orbit(A)[i])[0],4*n*h)
            for fs,B in groups:
                if K.cyclic and len(set(fs))>1:
                    J=F(K.mul(b,A)[0],4*n*h)
                    if (J-H)%1:
                        continue
                if (-H)%1 in sums(K,i,fs,B):
                    left.add((ds,h,S,H,fs,B))
    print('Dimension quotients, fields and tests',len(cases),
          *(c[k] for k in ('rays','roots','s','n','prod','proj')))
    for row in sorted(left):
        print('Last complementary evaluation',row)
    assert len(left)==2
    for ds,h,S,H,fs,B in left:
        assert (ds,h,S,H)==((5,40,40),80,F(13,40),F(3,40))
        assert B==(1,3,1) and fs in ((4,8,8,20),(5,8,8,10))

def run():
    finish()

if __name__=='__main__':
    run()
