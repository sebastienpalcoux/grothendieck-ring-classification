"""Exact six-member local cap completion over Q(sqrt(5)).

No numerical checkpoint or optimization package is used.  The seed is the
compact 18-by-3 formula, and the canonical Naimark frame is constructed
by exact_real_six_three_planes.py.
"""
from pathlib import Path
import sys,json,itertools
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from exact_cap_completion_model import G,K,blocks,T,Ts,Os,perms
r=K.unit;z=K.zero;o=K.one
I18=DomainMatrix.eye(18,K).to_dense();H=I18-G
tr=lambda A:sum((A.rep.getitem(i,i)for i in range(A.shape[0])),z)

def block(A,i,j):return A.extract(range(3*i,3*i+3),range(3*j,3*j+3)).to_dense()

for perm,O,X in zip(perms,Os,Ts):
 assert(O.transpose()*G*O-G).is_zero_matrix
 assert(X-X.transpose()).is_zero_matrix and(X*X-X).is_zero_matrix and tr(X)==K(3)
 print('Exact orbit member',perm,'verified',flush=True)

a2=(K(7)-K(3)*r)/K(6);b2=K(2)/K(3);gamma=(K(8)-K(2)*r)/K(9)
D2=H*a2+G*b2
Dinv2=H*(o/a2)+G*(o/b2)
alpha=K(4)*a2/(K(9)*gamma)
sumT=DomainMatrix.zeros((18,18),K).to_dense()
for i,X in enumerate(Ts):
 sumT=sumT+X
 assert(X*H*X-X*alpha).is_zero_matrix
 for j,Y in enumerate(Ts):
  assert(X*Dinv2*Y-(X*(o/gamma)if i==j else DomainMatrix.zeros((18,18),K).to_dense())).is_zero_matrix
assert(sumT-D2*(o/gamma)).is_zero_matrix
print('Exact weighted orthogonality, constituent compression, and completeness verified.',flush=True)

# Every real three-dimensional compression is a maximal regular simplex.
tau=(K(4)-r)/K(9)
gdiag=(K(56)-K(23)*r)/K(243)
goff=(K(14)-K(5)*r)/K(243)
for i in range(6):
 Rs=[block(X,i,i)*gamma for X in Ts]
 for j,X in enumerate(Rs):
  assert tr(X)==tau
  for k,Y in enumerate(Rs):
   assert tr(X*Y)==(gdiag if j==k else goff),(i,j,k)
print('PASS: all 36 positive qutrit effects have the exact forced simplex Gram matrices.')

# Save portable exact integer data for all six T_j and their signed transports.
def coeffs(A):
 rows=[]
 for row in A.to_list():
  rr=[]
  for x in row:
   ex=sp.expand(K.to_sympy(x));rr.append([str(ex.coeff(sp.sqrt(5),0)),str(ex.coeff(sp.sqrt(5),1))])
  rows.append(rr)
 return rows
out={'field':'Q(sqrt(5))','permutations':[list(q)for q in perms],
     'T':[coeffs(X)for X in Ts],
     'O':[[[int(K.to_sympy(x))for x in row]for row in A.to_list()]for A in Os],
     'scope':'Six exact local four-point projectors; no associator is asserted.'}
Path(__file__).with_name('exact_cap_completion_family.json').write_text(json.dumps(out,indent=2)+'\n')
