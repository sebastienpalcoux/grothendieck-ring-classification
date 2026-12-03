"""Bound the odd-sign part of the regular SL(2,Z/16) representation at six twists.

Central elements are encoded by their coefficient on each conjugacy class.
The dimension is obtained from the identity coefficient of an idempotent.
"""
from itertools import product
from collections import Counter
import numpy as np

p=786433
one=(1,0,0,1)
S=(0,15,1,0);T=(1,1,0,1)
def mult(x,y):
 a,b,c,d=x;e,f,g,h=y
 return (a*e+b*g)%16,(a*f+b*h)%16,(c*e+d*g)%16,(c*f+d*h)%16
def invm(x):
 a,b,c,d=x;return d,-b%16,-c%16,a
GG=set(x for x in product(range(16),repeat=4) if (x[0]*x[3]-x[1]*x[2])%16==1)
classes=[];lookup={}
while GG:
 rep=min(GG);B={rep};todo=[rep]
 while todo:
  x=todo.pop()
  for a in (S,T):
   xx=mult(mult(a,x),invm(a))
   if xx not in B:B.add(xx);todo.append(xx)
 for x in B: lookup[x]=len(classes)
 GG-=B;classes.append(sorted(B))
order=len(lookup);k=len(classes)
assert order==3072
struc=np.zeros((k,k,k),dtype='int64')
for l,kk in enumerate(classes):
 for x,ci in lookup.items():
  j=lookup[mult(invm(x),kk[0])];struc[ci,j,l]+=1
def multiply(x,y):return y @ (x@struc.reshape(k,-1)%p).reshape(k,k)%p
def power(a,n):
 r=np.zeros(k,dtype='int64');r[lookup[one]]=1
 while n:
  if n%2:r=multiply(r,a)
  a=multiply(a,a);n//=2
 return r
def check():
    rr=next(t for t in (pow(i,(p-1)//16,p) for i in range(2,p)) if pow(t,8,p)!=1)
    allowed=[3,5,10,11,13,14]
    B=np.zeros(k,dtype='int64');B[lookup[one]]=16*order
    for j in range(16):
     a=lookup[(1,j,0,1)];B[a]-=order//len(classes[a])*sum(pow(rr,-t*j,p) for t in allowed)
    nonzero=power(B%p,p-1)
    Z=np.zeros(k,dtype='int64');Z[lookup[one]]=1;Z[lookup[(15,0,0,15)]]=-1;Z=Z*pow(2,-1,p)%p
    zero=power(B,0)-nonzero
    both=multiply(zero,Z)
    assert np.array_equal(multiply(both,both),both)
    assert (order*int(both[lookup[one]])%p)==18
    print('3072 group elements, 76 conjugacy classes, odd permitted regular subspace dimension at most 18.')

if __name__=='__main__':
    check()
