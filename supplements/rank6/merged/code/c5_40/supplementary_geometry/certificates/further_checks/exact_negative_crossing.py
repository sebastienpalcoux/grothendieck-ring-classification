"""Exact counterexample to positivity of I2 from linear Izumi symmetries alone.

No Gram equations or affine cap equations are asserted.  This is a
counterexample to an auxiliary inequality, not to categorifiability.
"""
from fractions import Fraction
from itertools import product
from sympy import QQ

F=QQ.cyclotomic_field(30);z=F.unit;q=z**6;c=z**5
r=q+q**-1-q**2-q**-2
assert r*r==F(5)
zero=F.zero

def conj(x):
    return sum((F(a)*z**(-j)for j,a in enumerate(reversed(x.to_list()))),zero)

f=[(F(int(g==0))+(c*q**(-2*g*g)+conj(c))/r)/3 for g in range(5)]
assert all(sum((q**(g*h-2*g*g)*f[h]for h in range(5)),zero)/r==conj(c)*f[g]for g in range(5))
assert all(f[g]==q**(-2*g*g)*conj(f[-g%5])for g in range(5))
assert sum((conj(x)*x for x in f),zero)==(5+r)/15

entries=[((4,4,6,7),1),((4,4,7,6),1),((4,6,5,6),1),((4,6,6,5),1),
((4,7,5,7),-1),((4,7,7,5),-1),((5,5,6,7),1),((5,5,7,6),1),
((5,6,4,6),-1),((5,6,6,4),-1),((5,7,4,7),1),((5,7,7,4),1),
((6,4,5,6),1),((6,4,6,5),1),((6,5,4,6),-1),((6,5,6,4),-1),
((6,7,4,4),-1),((6,7,5,5),-1),((7,4,5,7),-1),((7,4,7,5),-1),
((7,5,4,7),1),((7,5,7,4),1),((7,6,4,4),-1),((7,6,5,5),-1)]
K=dict(entries)
cp=lambda a:1 if a<4 else 5
sg=lambda a:3*(a%2)
# The three exact monomial symmetries on the R eigenphase5 sector.
for key in product(range(8),repeat=4):
    a,b,t,u=key;x=K.get(key,0)
    rows=[((b,t^1,a^1,u),5-3-sg(a)-sg(t)-cp(u)),
          ((t^1,u^1,a^1,b^1),sum(map(sg,key))+cp(a)-cp(t)),
          ((t,b^1,a,u^1),sg(b)+sg(u))]
    for target,e in rows:assert F(K.get(target,0))==c**e*x
# All entries are real, so conjugation in the third symmetry is harmless.
assert sum(x*x for x in K.values())==24

M=[[K.get((p,y,v,u),0)for y,u in product(range(4,8),repeat=2)]
   for p,v in product(range(4,8),repeat=2)]
Q=[[-sum(M[a][i]*M[a][j]for a in range(16))for j in range(16)]for i in range(16)]
I2=sum(Q[4*y+t][4*u+w]*Q[4*w+t][4*u+y]
       for y,t,u,w in product(range(4),repeat=4))
assert I2==-16
assert Fraction(I2,24**2)==-Fraction(1,36)
print('Verified all linear monomial symmetries and the exact Gaussian R eigenvector.')
print('Integer tensor: squared norm24, twisted crossing−16.')
print('Therefore I2/||b||^4=−1/36 exactly; at ||b||=8, I2=−1024/9.')
