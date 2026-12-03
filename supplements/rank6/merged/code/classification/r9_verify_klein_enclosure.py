"""Rigorous dyadic enclosures for the complete Ising-semion coefficient pentagon.

Run with an optional number of fractional bits and a path to a compressed exact
edge list. Without an edge list the five maps are compiled from the fusion trees.
"""
from functools import cache
from math import isqrt
from pathlib import Path
import gzip
import json
import sys
import numpy as np

class Arithmetic:
    def __init__(self, bits):
        self.bits = bits
        self.scale = 1 << bits
        self.zero = (0, 0)
        self.one = self.integer(1)
        self.s2, self.s3 = (self.sqrt(self.integer(k)) for k in (2, 3))
        self.s6 = self.multiply(self.s2, self.s3)
        real = self.divide(self.sqrt(self.add(self.integer(2), self.s2)), 2)
        imag = self.divide(self.sqrt(self.add(self.integer(2), self.negate(self.s2))), 2)
        self.roots = [(self.one, self.zero)]
        for _ in range(15):
            self.roots.append(self.complex_product(self.roots[-1], (real, imag)))
        self.inverse_sqrt = (self.one, self.divide(self.s2, 2), self.divide(self.one, 2))
    def integer(self, k):
        return (k * self.scale, k * self.scale)
    @staticmethod
    def add(x, y):
        return x[0] + y[0], x[1] + y[1]
    @staticmethod
    def negate(x):
        return -x[1], -x[0]
    @staticmethod
    def divide(x, d):
        assert d > 0
        return x[0] // d, -((-x[1]) // d)
    @staticmethod
    def times_integer(x, k):
        a,b=k*x[0],k*x[1]
        return min(a,b),max(a,b)
    def multiply(self, x, y):
        p = [a*b for a in x for b in y]
        return min(p) >> self.bits, -((-max(p)) >> self.bits)
    def sqrt(self,x):
        assert x[0]>=0
        return isqrt(x[0] << self.bits), isqrt(x[1] << self.bits)+1
    def radical(self, terms):
        vals=(self.one,self.s2,self.s3,self.s6);x=self.zero
        for a,t in zip(terms[:4],vals):
            x=self.add(x,self.times_integer(t,a))
        if terms[:4]==[0,0,0,0]:return self.zero
        return self.sqrt(self.divide(x,terms[-1]))
    def complex_product(self,x,y):
        a,b=x;c,d=y
        return self.add(self.multiply(a,c),self.negate(self.multiply(b,d))),self.add(self.multiply(a,d),self.multiply(b,c))
    @cache
    def root(self,k,p):
        return tuple(self.multiply(z,self.inverse_sqrt[p]) for z in self.roots[k%16])
    def matrix(self,n,entries):
        a=np.zeros((n,n),dtype=object);b=np.zeros_like(a);rad=0
        for (r,s),(re,im) in entries.items():
            x=(re[0]+re[1])//2;y=(im[0]+im[1])//2;a[r,s]=x;b[r,s]=y
            rad=max(rad,max(x-re[0],re[1]-x)+max(y-im[0],im[1]-y))
        return a,b,rad
    def matrix_product(self,x,y):
        a,b,rx=x;c,d,ry=y;n=a.shape[1]; assert n==c.shape[0]
        mx=max((abs(a)+abs(b)).ravel());my=max((abs(c)+abs(d)).ravel())
        r=-((-n*(mx*ry+my*rx+rx*ry))>>self.bits)+2
        return (a@c-b@d)>>self.bits,(a@d+b@c)>>self.bits,r
    @staticmethod
    def discrepancy(x,y):
        a,b,rx=x;c,d,ry=y
        return max((abs(a-c)+abs(b-d)).ravel())+rx+ry
    def edge(self,n,records,coefficients):
        entries={}
        for ix,j,phase,power in records:
            r,s=divmod(ix,n);q=self.complex_product(coefficients[j],self.root(phase,power))
            x,y=entries.get((r,s),(self.zero,self.zero))
            entries[r,s]=self.add(x,q[0]),self.add(y,q[1])
        return self.matrix(n,entries)

def verify(bits,data,source):
    ar=Arithmetic(bits);rads=[ar.radical(row) for row in source['radicands']]
    def signed(idx):return rads[idx] if idx>=0 else ar.negate(rads[-idx])
    coeff=[(ar.one,ar.zero)]+[(signed(r),signed(i)) for r,i in source['coefficients']]
    assert len(coeff)==282
    maximum=0;offset=1
    for n in (2,2,8,9,8,8):
        a,b,r=ar.matrix(n,{divmod(i,n):q for i,q in enumerate(coeff[offset:offset+n*n])})
        gram=ar.matrix_product((a.T,-b.T,r),(a,b,r))
        unit=ar.matrix(n,{(i,i):(ar.one,ar.zero) for i in range(n)})
        maximum=max(maximum,ar.discrepancy(gram,unit));offset+=n*n
    for sector,n in [('000',9),('001',8),('020',8),('021',8),('110',68),('111',68)]:
        a,b,c,d,e=[ar.edge(n,data[f'e{j}_{sector}_{n}'],coeff) for j in range(5)]
        long=ar.matrix_product(c,ar.matrix_product(b,a));short=ar.matrix_product(e,d)
        maximum=max(maximum,ar.discrepancy(long,short))
    return bits-maximum.bit_length()

if __name__=='__main__':
    bits=int(sys.argv[1]) if len(sys.argv)>1 else 512
    if len(sys.argv)>2:
        with gzip.open(sys.argv[2],'rt') as fd:data=json.load(fd)
    else:
        from r9_klein_exact_edges import compile_edges
        data=compile_edges()
    source=json.loads(Path(__file__).with_name('r9_klein_radical_candidate.json').read_text())
    certified=verify(bits,data,source)
    print('Every unitarity and pentagon residual entry has complex absolute value below 2^(-%d).'%certified)
    assert certified>=bits-40
