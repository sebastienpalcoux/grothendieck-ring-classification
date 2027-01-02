"""Small exact fields for the catalogue audit. Descending monic input.
Elements in the power basis (constant coordinate first). No external algebra.
"""
from collections import defaultdict
from functools import cache
from itertools import product,permutations
from fractions import Fraction as F
from math import prod
if not __debug__:raise RuntimeError('Assertions required')

def pmul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return tuple(c)

def pprod(ps):
    r=(1,)
    for p in ps:r=pmul(r,p)
    return r

def peval(p,x):
    r=0
    for t in p:r=r*x+t
    return r

@cache
def irr(f):
    # Sufficient certificate: no monic factor of degree <= n/2 modulo some prime.
    assert f[0]==1 and all(int(u)==u for u in f)
    for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43):
        def divides(g):
            r=list(f)
            for i in range(len(r)-len(g)+1):
                a=r[i]%p
                if a:
                    for j,c in enumerate(g):r[i+j]-=a*c
            return all(not x%p for x in r)
        if not any(divides((1,)+g) for n in range(1,(len(f)-1)//2+1)
                   for g in product(range(p),repeat=n)):return p
    raise ArithmeticError(f)

def char(M):
    # Leibniz formula, computed as a subset recurrence.
    D={0:(1,)}
    for v in M:
        C={}
        for i,t in D.items():
            for j,a in enumerate(v):
                if i>>j&1:continue
                u=pmul(t,(int(j==len(t)-1),-a))
                k=i|1<<j
                s=(-1)**((i>>j).bit_count())
                C[k]=tuple(x+s*y for x,y in zip(C.get(k,[0]*len(u)),u))
        D=C
    q=D.popitem()[1]
    assert not D and q[0]==1
    return q

def solve(A,b):
    # solution of a full-column-rank system, else None if inconsistent
    M=[list(map(F,(*v,x))) for v,x in zip(A,b,strict=True)]
    n=len(A[0])
    for i in range(n):
        j=next(k for k in range(i,len(M)) if M[k][i])
        M[j],M[i]=M[i],M[j]
        M[i]=[x/M[i][i] for x in M[i]]
        for k in range(len(M)):
            if i!=k and M[k][i]:
                M[k]=[x-M[k][i]*y for x,y in zip(M[k],M[i])]
    if any(v[-1] for v in M[n:]):return None
    return tuple(v[-1] for v in M[:n])

class Field:
    def __init__(self,poly,bracket=None):
        self.f=tuple(poly)
        irr(self.f)
        self.n=len(poly)-1
        self.zero=(0,)*self.n
        self.one=self.const(1)
        self.x=self.reduce([0,1])
        if bracket:
            a,b=map(F,bracket)
            assert a>=0 and a<b and peval(poly,a)*peval(poly,b)<0
            self.bounds=a,b
    def const(self,a):return (a,)+self.zero[1:]
    def reduce(self,L):
        m=list(L)+[0]*max(0,self.n-len(L))
        while len(m)>self.n:
            a=m.pop()
            for i,r in enumerate(self.f[1:]):m[-1-i]-=r*a
        return tuple(m)
    def point(self,*e):return self.reduce(e)
    def scale(self,v,u):return tuple(x*u for x in v)
    def add(self,*args):return tuple(map(sum,zip(*args))) if args else self.zero
    def mul(self,*args):
        r=self.one
        for v in args:r=self.reduce(pmul(r,v))
        return r
    def matrix(self,v):
        k=self.one
        A=[]
        for _ in range(self.n):
            A.append(self.mul(v,k))
            k=self.mul(k,self.x)
        return list(zip(*A))
    @cache
    def inv(self,v):return solve(self.matrix(v),self.one)
    @cache
    def minimal(self,v):
        a=[self.one]
        for _ in range(self.n):
            r=self.mul(a[-1],v)
            b=solve(list(zip(*a)),r)
            if b:
                g=(1,)+tuple(-c for c in b[::-1])
                assert pprod([g]*(self.n//len(a)))==char(self.matrix(v))
                return g
            a.append(r)
        raise ArithmeticError
    def interval(self,v):
        if self.n==1:return v[0],v[0]
        a,b=self.bounds
        t=[sorted((x*a**i,x*b**i)) for i,x in enumerate(v)]
        return tuple(map(sum,zip(*t)))
    def integral(self,v):return all(c%1==0 for c in self.minimal(v))

def qfield(c):
    if c<0:return Field([1,0,-c])
    from math import isqrt
    a=isqrt(c*10**16)
    return Field([1,0,-c],(F(a,10**8),F(a+1,10**8)))

def character_check(R,N,d):
    assert d[0]==R.one
    for i,a in enumerate(d):
        for j,b in enumerate(d):
            assert R.mul(a,b)==R.add(*(R.scale(d[k],x) for k,x in enumerate(N[i][j]) if x)),(i,j,a,b,N[i][j])
    return R.add(*(R.mul(v,v) for v in d))

def dimensions(n):
    """Explicit field model independent of the data file and dimension polynomials."""
    if n in (8,9):
        # y=2cos(pi/8)
        R=Field((1,0,-4,0,2),(F(1847759,10**6),F(1847760,10**6)))
        a,b=R.one,R.x
        c=R.point(-1,0,1)
        e=R.point(0,-2,0,1)
        d=(a,b,c,e,c,b,a)
    elif n in (12,13,23):
        # y=2cos(2pi/h), h=14,15,22 respectively. Recurrence for [2j+1].
        P,j={12:((1,-1,-2,1),1801937),13:((1,-1,-4,4,1),1827090),
             23:((1,-1,-4,3,3,-1),1918985)}[n]
        R=Field(P,(F(j,10**6),F(j+1,10**6)))
        d=[R.one,R.point(1,1)]
        while len(d)<7:d.append(R.add(R.mul(R.x,d[-1]),R.scale(d[-2],-1)))
        if n==23:d=d[:5]+[R.scale(d[5],F(1,2))]*2
    elif n in (2,10,11,16,17,21,29,30,31,32,33):
        c,rows={
          2:(6,[(1,0)]*6+[(0,1)]),
          10:(7,[(1,0)]*2+[(2,0)]*3+[(0,1)]*2),
          16:(3,[(1,0)]*4+[(2,0)]*2+[(0,2)]),
          21:(2,[(1,0),(2,2),(2,1),(2,1),(3,2),(1,1),(1,1)]),
          29:(15,[(1,0)]*6+[(3,1)]),
          30:(5,[(1,0),(9,4),(5,2),(5,2),(1,1),(4,2),(11,5)]),
          31:(2,[(1,0),(5,4),(5,4),(2,2),(2,2),(10,6),(11,8)]),
          32:(3,[(1,0)]*4+[(2,0)]*2+[(6,4)]),
          33:(5,[(1,0),(14,6)]+[(F(5,2),F(3,2))]*2+[(6,3)]+[(F(7,2),F(3,2))]*2)
        }[{11:10,17:16}.get(n,n)]
        R=qfield(c)
        d=rows
    else:
        R=Field((1,0))
        a={1:[1]*7,3:[1]*4+[2]*3,7:[1,1]+[2]*5,14:[1]*3+[2]*3+[3],18:[1]*3+[3]*4,
           19:[1]*4+[4]*3,20:[1,1,1,3,4,4,4],22:[1,1,4,4,5,5,6],24:[1]*5+[5]*2,
           25:[1,5,5,8,8,9,10],26:[1]*4+[2,2,6],28:[1]*6+[6]}[{4:3,5:3,6:3,15:14,27:26}.get(n,n)]
        d=list(map(R.const,a))
    return R,tuple(d)
