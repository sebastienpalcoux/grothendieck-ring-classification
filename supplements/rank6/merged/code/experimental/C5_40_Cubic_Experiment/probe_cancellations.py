"""Locate leading-cubic cancellations in the SU(2) invariant pentagon subset.

Sampling locates candidates only; it does not prove polynomial identities.
"""
from reproduce_cubic import *
from time import perf_counter
from scipy.linalg import svd

def leading_values(bb):
 E=np.zeros((4,5,5,2,2,2,2,2,2),complex)
 for j in range(4):
  I=np.arange(2*j,2*j+2);Ib=I^1
  for h,k in product(range(5),repeat=2):
   for g in range(5):
    aa=bb[g][np.ix_(I,I,np.arange(8),np.arange(8))]
    dd=bb[(g+h)%5][np.ix_(Ib,I,bars,np.arange(8))]
    cc=bb[(g+k)%5][np.ix_(I,I,np.arange(8),np.arange(8))]
    E[j,h,k]+=np.einsum('r,t,vwqs,ruts,pxqt->ruvwpx',c[I]*eps[I],eps*c.conj(),aa.conj(),dd,cc,optimize=True)
 return E

def coords(E):
 mat=E.transpose(0,1,2,5,6,3,4,7,8).reshape(4,5,5,8,8)
 sy=np.einsum('ia,...ij,ja->...',Sym,mat,Sym)/2
 mu=np.einsum('iam,...ij,jbm->...ab',V,mat,V)/np.sqrt(2)
 zz=np.concatenate([sy[...,None],mu.reshape(4,5,5,4)],axis=-1).ravel()
 return np.r_[zz.real,zz.imag]

def sample(rng):
 z=rng.normal(size=len(z0))*.2;z-=P.T@(P@z)
 return (B@(z/weights)).reshape(5,8,8,8,8)

if __name__=='__main__':
 rng=np.random.default_rng(452);tt=perf_counter();values=[]
 for k in range(800):
  values.append(coords(leading_values(sample(rng))))
  if (k+1)%100==0:print('samples',k+1,'seconds',perf_counter()-tt,flush=True)
 vals=np.array(values).T
 U,s,Vh=svd(vals,full_matrices=True,check_finite=False);rank=sum(s>1e-9)
 print('leading rank',rank,'tail significant',s[max(0,rank-8):rank+8],flush=True)
 L=U[:,rank:]
 tests=np.column_stack([coords(leading_values(sample(rng)))for _ in range(100)])
 print('independent leading residual',np.linalg.norm(L.T@tests),'norm',np.linalg.norm(tests),flush=True)
 diag=np.linalg.norm(vals,axis=1);print('zero coordinate count',sum(diag<1e-12),flush=True)
 for name in ['stored contracted-cubic moment ensemble']:
  zs=inputs['moment_z'];ee=np.mean([coords(cubic_values((B@(z/weights)).reshape(5,8,8,8,8)))for z in zs],axis=0)
  rem=L.T@ee
  print('ensemble',name,'full cubic norm',np.linalg.norm(ee),'cancellation norm',np.linalg.norm(rem),'max',max(abs(rem)),flush=True)
 # Nonconstant lower-degree contribution to these candidate identities.
 b0=(B@(z0/weights)).reshape(5,8,8,8,8);e0=L.T@coords(cubic_values(b0))
 var=np.column_stack([L.T@coords(cubic_values(b0+sample(rng)))-e0 for _ in range(40)])
 print('lower-degree constant norm',np.linalg.norm(e0),'variationnorm',np.linalg.norm(var),flush=True)
