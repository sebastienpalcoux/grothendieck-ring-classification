"""Sparse matrices over Z[1/2, zeta_16] for the Ising-semion recouplings."""
from functools import cache

@cache
def element(power, coefficients):
    if not any(coefficients):
        return (0, (0,)*8)
    while power and all(c % 2 == 0 for c in coefficients):
        coefficients = tuple(c//2 for c in coefficients)
        power -= 1
    return power, coefficients

ZERO = element(0,(0,)*8)
ONE = element(0,(1,0,0,0,0,0,0,0))

@cache
def root(i):
    i %= 16
    return element(0,tuple((1 if i < 8 else -1) if j == i%8 else 0 for j in range(8)))

@cache
def plus(x,y):
    if x==ZERO:return y
    if y==ZERO:return x
    a,v=x;b,w=y
    c=max(a,b)
    return element(c,tuple((u<<(c-a))+(t<<(c-b)) for u,t in zip(v,w)))

@cache
def times(x,y):
    if x==ONE:return y
    if y==ONE:return x
    a,v=x;b,w=y
    h=[0]*8
    for i,u in enumerate(v):
        if u:
            for j,t in enumerate(w):
                if t:h[(i+j)%8]+=(-1 if i+j>=8 else 1)*u*t
    return element(a+b,tuple(h))

@cache
def conjugate(x):
    a,v=x
    return element(a,(v[0],)+tuple(-v[i] for i in range(7,0,-1)))

INVSQRT2 = element(1,plus(root(2),root(-2))[1])
assert times(INVSQRT2,INVSQRT2)==element(1,ONE[1])

def add_entry(entries, pos, value):
    new=plus(entries.get(pos,ZERO),value)
    if new==ZERO:entries.pop(pos,None)
    else:entries[pos]=new

class Sparse:
    def __init__(self, entries):
        self.entries=entries
        self.nnz=len(entries)
    def __matmul__(self,other):
        rows={}
        for (k,j),v in other.entries.items():
            rows.setdefault(k,[]).append((j,v))
        out={}
        for (i,k),u in self.entries.items():
            for j,v in rows.get(k,()):
                add_entry(out,(i,j),times(u,v))
        return Sparse(out)
    def __add__(self,other):
        out=dict(self.entries)
        for k,v in other.entries.items():add_entry(out,k,v)
        return Sparse(out)
    def adjoint(self):
        return Sparse({(j,i):conjugate(v) for (i,j),v in self.entries.items()})
