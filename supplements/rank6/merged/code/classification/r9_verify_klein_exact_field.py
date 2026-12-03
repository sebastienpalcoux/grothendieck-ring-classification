"""Verify the Ising/semion associator by direct matrix multiplication in a degree-32 number field.

Requires NumPy. Coefficient arrays and the exact tree compiler should be beside the script.
No floating-point arithmetic or numerical tolerance is used.
"""
import gzip
import json
import sys
from fractions import Fraction as Q
from functools import cache
from math import lcm
from pathlib import Path
import numpy as np
from r9_klein_square_field import qvec, square_basis

HERE=Path(__file__).resolve().parent
raw=json.loads((HERE/'r9_klein_radical_candidate.json').read_text())
rad=list(map(qvec,raw['radicands']))
rad.extend([(Q(1,2),Q(1,4),Q(0),Q(0)), (Q(1,2),Q(-1,4),Q(0),Q(0))])
basis,_,roots=square_basis(rad)
assert basis==[qvec((4,-1,0,1,8)),qvec((-2,2,-1,1,24))]
# Generators: sqrt(2), sqrt(3), 8 sqrt(d1), 24 sqrt(d2), i.
relations=[{0:2},{0:3},{0:32,1:-8,3:8},{0:-48,1:48,2:-24,3:24},{0:-1}]
@cache
def product_terms(i,j):
 common=i&j
 if not common:return {i^j:1}
 mask=1<<(common.bit_length()-1);out={}
 for b,c in relations[mask.bit_length()-1].items():
  for ix,vc in product_terms(i^mask,j^mask).items():
   for iy,vb in product_terms(ix,b).items():out[iy]=out.get(iy,0)+c*vc*vb
 return {k:v for k,v in out.items() if v}
def plus(a,b):
 c=a.copy()
 for k,v in b.items():c[k]=c.get(k,0)+v
 return {k:v for k,v in c.items() if v}
def times(a,b):
 c={}
 for i,u in a.items():
  for j,v in b.items():
   for k,w in product_terms(i,j).items():c[k]=c.get(k,0)+u*v*w
 return {k:v for k,v in c.items() if v}
def radvalue(j):
 bits,coef=roots[abs(j)];sgn= -1 if j<0 else 1
 scale=(8 if bits&1 else 1)*(24 if bits&2 else 1)
 return {(bits<<2)+i:sgn*c/scale for i,c in enumerate(coef) if c}
complexunit={16:1}
zeta=plus(radvalue(len(rad)-2),times(complexunit,radvalue(len(rad)-1)))
one={0:Q(1)};isqrt2={1:Q(1,2)}
phase=[one]
for j in range(16):phase.append(times(phase[-1],zeta))
assert phase[16]==one and phase[4]==complexunit
factor={(e,l):times(v,p) for e,v in enumerate(phase[:16]) for l,p in enumerate((one,isqrt2,{0:Q(1,2)}))}
arr=[one]+[plus(radvalue(j),times(complexunit,radvalue(k))) for j,k in raw['coefficients']]
assert arr[73]==times(phase[14],{0:-3,1:2})
@cache
def entry(i,e,l):return times(arr[i],factor[e,l])
def matrix(n,sparse):
 den=lcm(*(v.denominator for a in sparse.values() for v in a.values()))
 m=np.zeros((32,n,n),dtype=object)
 for ij,a in sparse.items():
  for k,q in a.items():m[k,ij//n,ij%n]=int(q*den)
 return den,m
def multiply(a,b,level=5):
 if not level:return a @ b
 s=1<<(level-1);ax,ay=a[:s],a[s:];bx,by=b[:s],b[s:]
 p=multiply(ax,bx,level-1);q=multiply(ay,by,level-1)
 r=multiply(ax+ay,bx+by,level-1)-p-q
 lo=p.copy()
 for j in range(s):
  for i,v in relations[level-1].items():
   for k,f in product_terms(i,j).items():lo[k]+=v*f*q[j]
 return np.concatenate([lo,r])
def smul(A,B):
 da,a=A;db,b=B;return da*db,multiply(a,b)
def equal(A,B):
 da,a=A;db,b=B
 return np.array_equal(a*db,b*da)
def identity(n):
 x=np.zeros((32,n,n),dtype=object);x[0]=np.eye(n,dtype=object);return 1,x
def adjoint(A):
 d,a=A;v=a.transpose((0,2,1)).copy();v[16:]*=-1;return d,v
offset=1
for n in (2,2,8,9,8,8):
 A=matrix(n,{i:arr[offset+i] for i in range(n*n)});offset+=n*n
 assert equal(smul(adjoint(A),A),identity(n))
assert offset==len(arr)
if len(sys.argv)>1:
 with gzip.open(sys.argv[1],'rt') as f: edges=json.load(f)
else:
 from r9_klein_exact_edges import compile_edges
 edges=compile_edges()
for sector in sorted({k.split('_',1)[1] for k in edges}):
 n=int(sector.split('_')[-1]);matrices=[]
 for i in range(5):
  sparse={}
  for pos,idx,e,l in edges[f'e{i}_{sector}']:
   sparse[pos]=plus(sparse.get(pos,{}),entry(idx,e,l))
  matrices.append(matrix(n,sparse))
 A,B,C,D,E=matrices
 assert equal(smul(C,smul(B,A)),smul(E,D)),sector
 print('Exact pentagon',sector,flush=True)
print('All six associator blocks are unitary, and all six pentagon matrices agree over the exact degree-32 field.')
