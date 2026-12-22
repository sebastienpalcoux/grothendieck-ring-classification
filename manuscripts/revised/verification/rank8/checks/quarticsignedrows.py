"""Rational signed complement at an involution, without an equality of reciprocals."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from math import gcd, isqrt
from quartic import conductors
from quarticsignedsame import data, factor, matrix, shapes

def allowed(Fs,N,T):
    f=Counter(Fs)
    delta=Counter()
    for h in Fs:
        delta.update(factor(h))
    W={p for h,m in f.items() if m>1 for p in factor(h)}
    diff={p for p,r in delta.items() if r%2 and p!=2}-W
    for d in (5,8,12):
        if d==5 and 1000000*T>447214*N:
            continue
        if diff and (d!=5 or diff!={5}):
            continue
        yield d

@cache
def residues(f,m,N,B):
    if any(u>1 and b>u for b,u in zip(B,m)):
        return True
    b=[x//u for x,u in zip(B,m)]
    for p,r in factor(N).items():
        mass=Counter()
        for h,u,y in zip(f,m,b):
            mass[y%p]+=u*(N//h)
        if sum(v%p**r!=0 for v in mass.values())>1:
            return False
    return True

@cache
def lists():
    c=Counter()
    out=[]
    for f,m,N,T,D in shapes(allowed):
        c['shape']+=1
        for d,K,B,S,Q in data(f,m,N,T,D):
            c['column']+=1
            if not residues(f,m,N,B):
                continue
            c['local']+=1
            if matrix(f,m,N,T,d,K,B,S,Q):
                assert max(m)<=3 and sum(u>1 and k>u for u,k in zip(m,B))<=1
                assert N<=1470 and T<=656 and d in (5,8)
                out.append((d,N,T,S,Q))
    return c,out

M=10**10
@cache
def rt(g):
    return isqrt(g*M*M)

def minima(d,N,T,S,Q):
    A=(2*M*M-rt(d)*((T+Q)*M//N-10))//((2 if d==5 else 1)*d)
    assert A>=0
    J=(S*M//N-isqrt(A)-1)//2
    assert J>76*M//1000
    Z=T*J*M//(2*S*M-J*N)-10**4
    assert Z>M//20
    return J,Z

@cache
def cap(b,Z):
    if b*Z*Z>gcd(4,b)*M*M:
        return -1
    if b%2:
        return isqrt(M*M//b)+1
    v=2*M*M-rt(b)*Z
    return isqrt(v//b)+1 if v>=0 else -1

def quadratic(rows):
    for d,N,T,S,Q in rows:
        k=5 if d==5 else 2
        for V in range(1,570):
            if (V*T)%N or (V*S)%N:
                continue
            j=V*(V+4)
            for p in range(2,isqrt(j)+1):
                while j%(p*p)==0:
                    j//=p*p
            assert j>1
            if j==k:
                continue
            z=k*j//gcd(k,j)**2
            b,c=[g if g%4==1 else 4*g for g in (j,z)]
            w=T*isqrt(V*M*M//(V+4))//N-2
            assert any(g*w*w>gcd(g,4)*M*M for g in (b,c))

@cache
def fields():
    rows=lists()[1]
    limits=[minima(*r) for r in rows]
    L=defaultdict(set)
    for ds in conductors(350):
        for g in (5,8):
            if g not in ds or (ds[1]==ds[2] and g!=ds[0]):
                continue
            a=list(ds)
            a.remove(g)
            b,c=a
            for (d,N,T,S,Q),(J,Z) in zip(rows,limits):
                if d!=g:
                    continue
                B,C=cap(b,Z),cap(c,Z)
                if min(B,C)>=0 and B+C>=2*J-1:
                    L[g,b,c].add(F(T,N))
    return L

def run():
    c,rows=lists()
    quadratic(rows)
    L=fields()
    print('Rational signed rows',c['shape'],c['column'],c['local'],len(rows))
    print('Involution, possible fields',sorted(L))
    assert len(rows)==174 and len(L)==45 and sum(b==c for _,b,c in L)==12

if __name__=='__main__':
    run()
