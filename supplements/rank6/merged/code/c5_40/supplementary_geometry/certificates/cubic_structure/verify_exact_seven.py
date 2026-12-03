"""Exact certificate of the seven real leading-cubic directions per type.

Arithmetic is in Z[zeta_60], represented modulo Phi_60. Every monomial
coefficient is enumerated by exact_cubic_patterns.py; no random tests enter.
The final nonzero-minor certificate is checked modulo a split prime.
"""
from pathlib import Path
from itertools import product
from math import isqrt
import numpy as np,pickle,time
p=Path(__file__).resolve().parent;tick=time.monotonic();N=16
# Phi_60(x)=x^16+x^14-x^10-x^8-x^6+x^2+1.
low={14:1,10:-1,8:-1,6:-1,2:1,0:1}
def reduce(a):
 a=np.pad(np.asarray(a,dtype=np.int64),(0,max(0,31-len(a)))).copy()
 for k in range(len(a)-1,15,-1):
  v=a[k]
  if v:
   for j,c in low.items():a[k-16+j]-=v*c
 return a[:16]
def mul(a,b):return reduce(np.convolve(a,b))
one=np.zeros(16,dtype=np.int64);one[0]=1
powers=[]
for k in range(60):
 a=np.zeros(k+1,dtype=np.int64);a[k]=1;powers.append(reduce(a))
powers=np.array(powers)
Z=np.array([np.array([powers[(k+j)%60]for j in range(16)]).T for k in range(60)])
Conj=np.array([powers[-j%60]for j in range(16)]).T
phase=lambda a,k:np.asarray(a)@Z[k%60].T
bar=lambda a:np.asarray(a)@Conj.T
s5=powers[12]+powers[48]-powers[24]-powers[36]
# The original group basis functions have common denominator15.
fs=[]
for e,odd in [(1,False),(1,True),(3,False),(5,False),(5,True)]:
 w=np.zeros((5,16),dtype=np.int64)
 if odd:w[1]=powers[3];w[4]=-powers[3]
 else:w[0]=one
 F=lambda v:np.array([sum((phase(v[h],12*(g*h-2*g*g))for h in range(5)),np.zeros(16,dtype=np.int64))for g in range(5)])
 fw=F(w);ffw=F(fw)
 fs.append(5*w+np.array([mul(phase(s5,-10*e),v)for v in fw])+phase(ffw,-20*e))
fs=np.array(fs)
# Phi[m,h,k] is the group correlation numerator for ordered group modes.
Phi=np.zeros((125,25,16),dtype=np.int64)
for a,b,c in product(range(5),repeat=3):
 idx=25*a+5*b+c
 for h,k in product(range(5),repeat=2):
  Phi[idx,5*h+k]=sum((mul(bar(fs[a,g]),mul(fs[b,(g+h)%5],fs[c,(g+k)%5]))for g in range(5)),np.zeros(16,dtype=np.int64))
print('group correlations seconds',time.monotonic()-tick,flush=True)
# Inverse Gaussian Fourier transform, omitting its denominator5.
V=np.zeros_like(Phi)
for s,t in product(range(5),repeat=2):
 for h,k in product(range(5),repeat=2):V[:,5*s+t]+=phase(Phi[:,5*h+k],12*(-3*s*t-3*h*h-3*k*k+h*s+k*t))
Vphase=np.array([phase(V[m],5*ph)for m in range(125)for ph in range(12)])
pts=list(product(range(5),repeat=2));swap=np.array([5*t+s for s,t in pts]);cyc=np.array([5*(-s%5)+(t-s)%5 for s,t in pts])
Rswap=Vphase-Vphase[:,swap];Rcyc=Vphase-Vphase[:,cyc]
# K is the symmetric Fourier operator with invariant A2 quadratic form.
KV=np.zeros_like(Vphase)
for s,t in pts:
 qs=s*s+t*t-s*t
 for u,v in pts:
  qu=u*u+v*v-u*v;bil=2*s*u-s*v-t*u+2*t*v
  KV[:,5*s+t]+=phase(bar(Vphase[:,5*u+v]),12*(qs+2*bil+qu))
Rreal=5*Vphase-KV
allpatterns=pickle.load(open(p/'all_exact_cubic_patterns.pkl','rb'))
unique=sorted(set(pat for pats in allpatterns.values()for pat in pats))
print('precomputed',len(unique),'patterns; max numerator',max(np.max(abs(x))for x in [Vphase,Rswap,Rcyc,Rreal]),'seconds',time.monotonic()-tick,flush=True)
max_weight=sum(abs(c)for i,c in max(unique,key=lambda pat:sum(abs(c)for i,c in pat)))
max_entry=max(int(np.max(abs(x)))for x in [Vphase,Rswap,Rcyc,Rreal])
assert max_weight*max_entry<2**63
print('certified contraction absolute-sum bound',max_weight*max_entry,flush=True)
for no,pat in enumerate(unique):
 ids=np.array([i for i,c in pat]);cs=np.array([c for i,c in pat],dtype=np.int64)
 for name,R in [('swap',Rswap),('cycle',Rcyc),('real',Rreal)]:
  val=np.einsum('i,ijk->jk',cs,R[ids])
  if np.any(val):
   print('FAIL',no,name,pat,'max',np.max(abs(val)),flush=True);raise SystemExit(1)
print('ALL EXACT COEFFICIENT IDENTITIES PASS',len(unique),'seconds',time.monotonic()-tick,flush=True)
# Rank lower bound: evaluate the exact integer field coordinates modulo1801.
prime=1801
assert all(prime%p for p in range(2,isqrt(prime)+1))
primitive=next(g for g in range(2,prime)if all(pow(g,(prime-1)//r,prime)!=1 for r in [2,3,5]))
zeta=pow(primitive,(prime-1)//60,prime);ev=np.array([pow(zeta,k,prime)for k in range(16)],dtype=np.int64)
rankcert=[]
for j,pats in allpatterns.items():
 basis={};witness=[]
 for no,pat in enumerate(pats):
  ids=np.array([i for i,c in pat]);cs=np.array([c for i,c in pat],dtype=np.int64)
  coeff=np.einsum('i,ijk->jk',cs,Vphase[ids]);column=(coeff@ev)%prime
  original=column.copy()
  for piv,b in sorted(basis.items()):column=(column-column[piv]*b)%prime
  nz=np.flatnonzero(column)
  if len(nz):
   piv=int(nz[0]);column=column*pow(int(column[piv]),-1,prime)%prime;basis[piv]=column;witness.append((no,piv))
  if len(basis)==7:break
 assert len(basis)==7
 print('type',j,'exact rank>=7 mod',prime,'zeta=',zeta,'witness pattern/pivot',witness,flush=True)
 rankcert.append((j,witness))
print('EXACT REAL DIMENSION SEVEN FOR EACH TYPE',flush=True)
exclusive=pickle.load(open(p/'exclusive_exact_cubic_patterns.pkl','rb'))
for j,pats in exclusive.items():
 basis={};witness=[]
 for no,pat in enumerate(pats):
  ids=np.array([i for i,c in pat]);cs=np.array([c for i,c in pat],dtype=np.int64)
  coeff=np.einsum('i,ijk->jk',cs,Vphase[ids]);column=(coeff@ev)%prime
  for piv,b in sorted(basis.items()):column=(column-column[piv]*b)%prime
  nz=np.flatnonzero(column)
  if len(nz):
   piv=int(nz[0]);column=column*pow(int(column[piv]),-1,prime)%prime;basis[piv]=column;witness.append((no,piv))
  if len(basis)==7:break
 print('type',j,'exclusive-pattern rank',len(basis),'witness',witness,flush=True)
 assert len(basis)==7
print('EXACT COMBINED REAL DIMENSION TWENTY EIGHT',flush=True)
np.savez_compressed(p/'exact_seven_group_data.npz',fs=fs,V=V,zeta=zeta,prime=prime)
