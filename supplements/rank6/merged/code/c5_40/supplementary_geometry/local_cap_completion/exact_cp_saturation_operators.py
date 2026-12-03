"""Exact critical-rank CP operators for the canonical cap completion.

The unnormalized output gauge removes all square roots of 2.  Output
congruence cancels from K_m^* rho^{-1} K_n.  No floating candidate is read.
"""
from pathlib import Path
import json,pickle,time
import sympy as sp
from sympy.polys.matrices import DomainMatrix
import exact_cap_spin32_cp as cp
import exact_cap_completion_model as completion
K=cp.K;z=K.zero;o=K.one
started=time.time()
T=cp.dm([[completion.K.to_sympy(x)for x in row]for row in completion.T.to_list()])
A=[M*L for M in cp.M for L in cp.L]
Ks=[]
for m in range(4):
 rows=[]
 for i in range(6):
  for p in range(2):
   rows.append([cp.conj(A[3*j+a].rep.getitem(m,p))if i==j else z
                for j in range(6)for a in range(3)])
 Ks.append(DomainMatrix.from_list_flat([x for row in rows for x in row],(12,18),K).to_dense())
Khs=[cp.dagger(A)for A in Ks]
rho=DomainMatrix.zeros((12,12),K).to_dense()
for A,Ah in zip(Ks,Khs):rho=rho+A*T*Ah
assert(rho-cp.dagger(rho)).is_zero_matrix
print('Exact target rho built; seconds',round(time.time()-started,2),flush=True)
# rho*S^2 is similar to the normalized Hermitian target S*rho*S.
S2=DomainMatrix.diag([K(1)]*2+[K(2)]*10,K).to_dense()
R=rho*S2;I12=DomainMatrix.eye(12,K).to_dense();r=K.from_sympy(sp.sqrt(5))
roots=[(K(39)-K(15)*r)/K(88),(K(21)-K(3)*r)/K(22),(K(17)+K(7)*r)/K(44)]
poly=I12
for t in roots:poly=poly*(R-I12*t)
assert poly.is_zero_matrix
for j,t in enumerate(roots):
 P=I12
 for k,u in enumerate(roots):
  if j!=k:P=P*(R-I12*u)*(o/(t-u))
 assert cp.tr(P)==K([4,2,6][j])
print('Exact positive target spectrum:',[str(K.to_sympy(x))for x in roots],'multiplicities 4,2,6',flush=True)
rhoi=rho.inv()
print('Exact target inverse computed; seconds',round(time.time()-started,2),flush=True)
D=[]
for m in range(4):
 row=[]
 for n in range(4):
  X=Khs[m]*rhoi*Ks[n]
  assert(T*X*T-(T if m==n else DomainMatrix.zeros((18,18),K).to_dense())).is_zero_matrix
  row.append(X)
 D.append(row)
 print('Exact saturation row',m,'verified; seconds',round(time.time()-started,2),flush=True)
path=Path(__file__).with_suffix('.pkl')
# Serialize portable rational coefficients, avoiding algebraic-domain caches.
# Primitive-field rational coefficients are portable and avoid slow radical
# expression conversion for every one of the 5184 operator entries.
def elem(x):return [str(c)for c in x.to_list()]
def mat(A):return [[elem(x)for x in row]for row in A.to_list()]
data={'field_generator':'I + sqrt(3) + sqrt(5)',
      'field_minpoly':[str(c)for c in K.mod.to_list()],
      'coefficient_order':'descending powers, leading zero coefficients omitted',
      'K':[mat(A)for A in Ks],'rho':mat(rho),'rho_inverse':mat(rhoi),
      'D':[[mat(A)for A in row]for row in D]}
Path(__file__).with_suffix('.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
with path.open('wb')as f:pickle.dump(data,f)
print('PASS: all sixteen exact critical-rank operators saved.',flush=True)
