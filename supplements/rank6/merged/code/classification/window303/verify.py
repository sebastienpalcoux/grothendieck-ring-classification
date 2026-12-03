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

def quick(key):
 if not poly_test(char(matrix(key))):return 'rational dimension or nonabelian field'
 return reason(key)

def sign_at_largest(f, q):
    """Sign of q at the largest real root of irreducible f using Sturm isolation."""
    q=q%f
    if q.is_zero:
        return 0
    left,right=f.intervals()[-1][0]
    if left==right:
        return sp.sign(q.eval(left))
    while q.count_roots(left,right):
        left,right=f.refine_root(left,right,eps=(right-left)/2)
    return sp.sign(q.eval((left+right)/2))

def classify(result):
    _,_,p,global_poly,values=result
    p=sp.Poly(p,x,domain=sp.QQ)
    dims=[sp.Poly(v,x,domain=sp.QQ)%p for v in values]
    D=sum((a*a for a in dims),sp.Poly(0,x))%p
    if sign_at_largest(p,D-270)<=0:
        return "at most 270"
    if sign_at_largest(p,D-303)>0:
        return "above 303"
    def norm(q):
        return sp.Poly(q,x,domain=sp.QQ)%p
    def vector(*args):
        return Counter(a.as_expr() for a in dims)==Counter(norm(a).as_expr() for a in args)
    T=sp.Symbol('T')
    if p.as_expr()==x**4-130*x**2+13 and global_poly==T**2-286*T+676:
        return "quartic generator with quadratic total"
    for a in dims:
        if norm(a*a-2*a-1).is_zero and vector(1,a,a,a*a,a*a,a**3):
            return "silver dimensions"
        if norm(a*a-12*a-2).is_zero and vector(1,1,1,1,a,a):
            return "four invertibles at total level twelve"
        if norm(a*a-6*a-2).is_zero:
            for b in dims:
                if norm(b*b-2*b-1).is_zero and vector(1,1,a,b,b,a*b):
                    return "rank-three level six"
    raise AssertionError(result)

if __name__=='__main__':
    import sys
    keys=sorted({tuple(map(int,line.split())) for f in sys.argv[1:]
                for line in Path(f).read_text().splitlines()})
    assert len(keys)==113
    reasons,families,residual=Counter(),Counter(),[]
    for k in keys:
        result=quick(k)
        if isinstance(result,str):
            reasons[result]+=1
            continue
        residual.append(k)
        families[classify(result)]+=1
    expected=[tuple(map(int,row.split())) for row in
              Path(__file__).with_name('survivors.txt').read_text().splitlines()]
    assert residual==expected
    assert reasons=={'rational dimension or nonabelian field':64,
                     'global dimension is not a d-number':28,'weakly integral':2}
    assert families=={'at most 270':9,'above 303':2,'silver dimensions':1,
                      'quartic generator with quadratic total':1,'rank-three level six':1,
                      'four invertibles at total level twelve':5}
    print(reasons)
    print(families)
