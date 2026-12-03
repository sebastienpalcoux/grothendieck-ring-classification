from pathlib import Path
from collections import Counter
import sys, math
import sympy as sp
import numpy as np
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from fields import reason
from itertools import combinations_with_replacement
x=sp.Symbol('y')
ij=list(combinations_with_replacement(range(1,5),2))
def matrix(key):
 m,*rest=key;M=np.zeros((6,6),dtype=np.int64);M[5,5]=m
 for (i,j),k in zip(ij,rest[4:]):M[i,j]=M[j,i]=k
 for i,k in enumerate((1,*rest[:4])):M[5,i]=M[i,5]=k
 return M
def char(M):
 S=M.copy(); trace=[None, int(S.trace())]; co=[1]
 for i in range(2,7):
  S=S@M;trace.append(int(S.trace()))
 for k in range(1,7):co.append(-sum(co[k-j]*trace[j] for j in range(1,k+1))//k)
 return tuple(co)
@lru_cache(None)
def poly_test(co):
 factors=sp.Poly.from_list(co,x).factor_list()[1]
 for f,_ in factors:
  if all(c>=0 for c in f.shift(10).all_coeffs()) and f.eval(10)!=0:continue
  d=f.degree()
  if d==1:continue
  if d>=5:
   # In an abelian splitting field an unramified Frobenius acts with equal
   # cycle lengths on the conjugates of a primitive field generator.
   obstructed=False
   for prime in (2,3,5,7,11,13,17,19,23,29):
    mod=sp.Poly(f.as_expr(),x,modulus=prime)
    if mod.gcd(mod.diff()).degree():continue
    degrees={v.degree() for v,_ in mod.factor_list()[1]}
    if len(degrees)>1:
     obstructed=True
     break
   if obstructed or not f.galois_group()[0].is_abelian:continue
  if d==3 and not math.isqrt(int(f.discriminant()))**2==f.discriminant():continue
  if d==4 and not f.galois_group()[0].is_abelian:continue
  return True
 return False

def dimension_family(result):
 """Identify the complete vector by polynomial identities in Q[y]."""
 _,_,factor,D,values = result
 T=sp.Symbol("T")
 modulus=sp.Poly(factor,x,domain=sp.QQ)
 dims=[sp.Poly(v,x,domain=sp.QQ)%modulus for v in values]
 def norm(v):
  return sp.Poly(v,x,domain=sp.QQ)%modulus
 def roots(p,q):
  return [v for v in dims if norm(v*v-p*v-q).is_zero]
 def vector(*entries):
  from collections import Counter
  return Counter(v.as_expr() for v in dims)==Counter(norm(e).as_expr() for e in entries)
 one=norm(1)
 if sp.Poly(D,T)==sp.Poly(T**2-290*T+2900,T):
  assert sp.Poly(D,T).count_roots(270,sp.oo)==1
  return "above cap"
 for small,constant in [(1,2),(2,5),(3,10)]:
  for y in roots(10,constant):
   if vector(1,1,small,small,y,y):
    return f"integral small dimensions {small}"
 for b in roots(4,6):
  if vector(1,1,1,b,b,2*b+3):return "three invertibles"
 for b in roots(3,2):
  if vector(1,1,b,b,b,3*b+2):return "sqrt17"
 for ap,aq,bp,bq in [(2,2,5,1),(4,2,3,1)]:
  for a in roots(ap,aq):
   for b in roots(bp,bq):
    if vector(1,1,a,b,b,a*b):return f"quartic rank three {ap}"
 for a in roots(2,1):
  for b in roots(5,5):
   if vector(1,2,a,2*a,b,a*b):return "quartic dimension two"
 raise ValueError(result)

def quick(key):
 if not poly_test(char(matrix(key))):return 'rational dimension or nonabelian field'
 return reason(key)
if __name__=='__main__':
 keys=sorted({tuple(map(int,line.split())) for f in sys.argv[1:] for line in Path(f).read_text().splitlines()})
 with ProcessPoolExecutor(6) as pool:
  assert len(keys)==22226
  ct=Counter()
  residual=[]
  families=Counter()
  for k,r in zip(keys,pool.map(quick,keys,chunksize=48)):
   if isinstance(r,str):ct[r]+=1
   else:
    ct['remaining']+=1
    residual.append(k)
    families[dimension_family(r)]+=1
    print(k,r,flush=True)
  expected = [tuple(map(int,line.split())) for line in
              Path(__file__).with_name('survivors.txt').read_text().splitlines()]
  assert residual == expected
  assert ct == {'rational dimension or nonabelian field':22121,
                'nonabelian dimension field':16,'weakly integral':1,
                'nonintegral simple dimension':43,
                'global dimension is not a d-number':32,'remaining':13}
  assert families=={'above cap':1,'integral small dimensions 1':1,
                    'integral small dimensions 2':3,'integral small dimensions 3':3,
                    'three invertibles':1, 'sqrt17':1, 'quartic dimension two':1,
                    'quartic rank three 2':1,'quartic rank three 4':1}
  print(len(keys),ct)
  print(families)
