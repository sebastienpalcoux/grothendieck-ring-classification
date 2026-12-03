"""Exact coefficients of the product WZW category and its canonical Lagrangian algebra."""
from functools import cache
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
try: import r9_verify_half_realization as E
except ImportError: from qresearch import halfexact as E
C=[(0,0),(10,2),(6,0),(4,2),(3,1),(7,1)]
Z=C[0];J=C[1];D=E.dint;P=Path(__file__).resolve().parent
raw=json.loads((P/'r9_ising_bridge.json').read_text())
rad=[D(1),(2,0,1,0),(3,0,1,0),(1,0,1,0),E.sc((1,0,1,0),Fraction(1,2)),E.sc((3,0,1,0),Fraction(1,2)),E.THREE,D(3)]
def wzw(a,b,c):
 def ph(k,a,b,c):
  Cas=lambda x:x*(x+2)
  return 48*((a+b-c)//2)+(48//(4*(k+2)))*(Cas(c)-Cas(a)-Cas(b))
 return E.roots[(ph(10,a[0],b[0],c[0])+ph(2,a[1],b[1],c[1])+48*a[1]*b[1])//2%48]
M={(C[a],C[b],C[c]):E.csc((E.real if abs(i)==1 else E.ci)(E.radical(rad[j])),1 if i>0 else -1) for a,b,c,i,j in raw['canonical']}
def verify():
 for (a,b,c),z in M.items():
  assert z==E.cmul(wzw(a,b,c),M[b,a,c])
  if a==Z or b==Z:assert z==E.one
 for a,b,c,d in product(C,repeat=4):
  for f in E.of(b,c):
   if d not in E.of(a,f):continue
   v=E.zero
   for e in C:
    if (a,b,e) in M and (e,c,d) in M:
     v=E.cplus(v,E.cmul(E.cmul(M[a,b,e],M[e,c,d]),E.fs(a,b,c,d,e,f)))
   rhs=E.cmul(M.get((b,c,f),E.zero),M.get((a,f,d),E.zero));assert rhs==v
 # Dagger Frobenius on L^2; taking adjoints gives the second equality.
 for a,b,d,f in product(C,repeat=4):
  for t in set(E.of(a,b)).intersection(E.of(d,f)):
   rhs=E.cmul(M.get((a,b,t),E.zero),E.conj(M.get((d,f,t),E.zero)))
   lhs=E.zero
   for e in C:
    if (e,f,b) in M and (a,e,d) in M:
     lhs=E.cplus(lhs,E.cmul(E.fs(a,e,f,t,d,b),E.cmul(E.conj(M[e,f,b]),M[a,e,d])))
   assert lhs==rhs
 for c in C:
  val=E.zero
  for (a,b,c0),z in M.items():
   if c==c0:val=E.cplus(val,E.cmul(z,E.conj(z)))
  assert val==E.real(E.base((12,0,4,0)))
 print('Certified the six-summand commutative special algebra in the WZW product.')
if __name__=='__main__':verify()
