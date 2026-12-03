"""Portable numerical experiment for a necessary cubic subset of C5+40.

This does not construct a category or prove nonexistence. See README.txt.
"""
import numpy as np
from scipy.sparse import load_npz
from pathlib import Path
from itertools import product
p=Path(__file__).resolve().parent
inputs=np.load(p/'numerical_input.npz')
B=load_npz(p/'homogeneous_basis.npz')
weights=inputs['weights'];z0=inputs['z0'];P=inputs['P']
d=20+9*np.sqrt(5);q=np.exp(2j*np.pi/5)
eps=(-1.)**np.arange(8);bars=np.arange(8)^1
v=np.eye(8).ravel()/np.sqrt(8)
G=np.array([np.eye(64)/5 for _ in range(5)],complex)
G[0]-=8/d*np.outer(v,v)
def to_mat(z):
 return (B@(z/weights)).reshape(5,8,8,8,8).transpose(0,1,3,2,4).reshape(5,64,64)
def to_coeff(mat):
 vv=mat.reshape(5,8,8,8,8).transpose(0,1,3,2,4).ravel()
 return np.asarray(B.conj().T@vv).real/weights
c=np.array([np.exp(1j*np.pi/3)]*4+[np.exp(-1j*np.pi/3)]*4)
# Schur-Weyl projection for (C^2)^tensor3, with real Clebsch-Gordan vectors.
Sym=np.zeros((8,4));Sym[0,0]=Sym[7,3]=1
Sym[[1,2,4],1]=1/np.sqrt(3);Sym[[3,5,6],2]=1/np.sqrt(3)
V=np.zeros((8,2,2));V[[2,4],0,0]=[1,-1]/np.sqrt(2);V[[3,5],0,1]=[1,-1]/np.sqrt(2)
V[[1,2,4],1,0]=[2,-1,-1]/np.sqrt(6);V[[3,5,6],1,1]=[1,1,-2]/np.sqrt(6)
def sw_twirl(E):
 mat=E.transpose(0,1,2,5,6,3,4,7,8).reshape(4,5,5,8,8)
 sy=np.einsum('ia,...ij,ja->...',Sym,mat,Sym)/4
 mu=np.einsum('iam,...ij,jbm->...ab',V,mat,V)/2
 out=sy[...,None,None]*(Sym@Sym.T)+np.einsum('iam,...ab,jbm->...ij',V,mu,V)
 return out.reshape(4,5,5,2,2,2,2,2,2).transpose(0,1,2,5,6,3,4,7,8)

def cubic_values(bb):
 E=np.zeros((4,5,5,2,2,2,2,2,2),complex)
 for j in range(4):
  I=np.arange(2*j,2*j+2);Ib=I^1
  for h,k in product(range(5),repeat=2):
   ee=np.zeros((2,2,2,2,2,2),complex)
   for g in range(5):
    aa=bb[g][np.ix_(I,I,np.arange(8),np.arange(8))]
    dd=bb[(g+h)%5][np.ix_(Ib,I,bars,np.arange(8))]
    cc=bb[(g+k)%5][np.ix_(I,I,np.arange(8),np.arange(8))]
    ee+=np.einsum('r,t,vwqs,ruts,pxqt->ruvwpx',c[I]*eps[I],eps*c.conj(),aa.conj(),dd,cc,optimize=True)
   a2=bb[k][np.ix_(I,np.arange(8),I,I)]
   b2=bb[h][np.ix_(I,Ib,np.arange(8),Ib)]
   ee-=q**(-h*k)*np.einsum('u,w,pyvr,xwyu->ruvwpx',eps[I],eps[I],a2,b2,optimize=True)
   for r,v,p1 in product(range(2),repeat=3):
    ee[r,r,v,v^1,p1,p1^1]+=c[I[r]]*eps[Ib[p1]]*eps[I[v]]/(d*np.sqrt(5))
   E[j,h,k]=ee
 return E

def cubic_grad(bb,GE):
 # GE is a complex Euclidean gradient for the output E (df=Re <GE,dE>).
 out=np.zeros_like(bb)
 for j in range(4):
  I=np.arange(2*j,2*j+2);Ib=I^1
  for h,k in product(range(5),repeat=2):
   gg=GE[j,h,k]
   for g in range(5):
    aa=bb[g][np.ix_(I,I,np.arange(8),np.arange(8))]
    dd=bb[(g+h)%5][np.ix_(Ib,I,bars,np.arange(8))]
    cc=bb[(g+k)%5][np.ix_(I,I,np.arange(8),np.arange(8))]
    ga=np.einsum('ruvwpx,r,t,ruts,pxqt->vwqs',gg.conj(),c[I]*eps[I],eps*c.conj(),dd,cc,optimize=True)
    gd=np.einsum('ruvwpx,r,t,vwqs,pxqt->ruts',gg,c[I].conj()*eps[I],eps*c,aa,cc.conj(),optimize=True)
    gc=np.einsum('ruvwpx,r,t,vwqs,ruts->pxqt',gg,c[I].conj()*eps[I],eps*c,aa,dd.conj(),optimize=True)
    out[g][np.ix_(I,I,np.arange(8),np.arange(8))]+=ga
    out[(g+h)%5][np.ix_(Ib,I,bars,np.arange(8))]+=gd
    out[(g+k)%5][np.ix_(I,I,np.arange(8),np.arange(8))]+=gc
   a2=bb[k][np.ix_(I,np.arange(8),I,I)]
   b2=bb[h][np.ix_(I,Ib,np.arange(8),Ib)]
   ga2=-q**(h*k)*np.einsum('ruvwpx,u,w,xwyu->pyvr',gg,eps[I],eps[I],b2.conj(),optimize=True)
   gb2=-q**(h*k)*np.einsum('ruvwpx,u,w,pyvr->xwyu',gg,eps[I],eps[I],a2.conj(),optimize=True)
   out[k][np.ix_(I,np.arange(8),I,I)]+=ga2
   out[h][np.ix_(I,Ib,np.arange(8),Ib)]+=gb2
 return out

def actual_fg(z,detail=False):
 z=z-P.T@(P@(z-z0));m=to_mat(z);res=m.conj().transpose(0,2,1)@m-G
 bb=(B@(z/weights)).reshape(5,8,8,8,8);E=cubic_values(bb)
 a=np.sum(abs(res)**2);b=np.sum(abs(E)**2)
 if detail:return a,b,np.max(abs(E))
 gr=to_coeff(4*m@res)
 cb=cubic_grad(bb,2*E);gr+=np.asarray(B.conj().T@cb.ravel()).real/weights
 gr-=P.T@(P@gr)
 return a+b,gr


if __name__=='__main__':
 import argparse
 from scipy.optimize import minimize
 from time import perf_counter
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--iterations',type=int,default=0)
 parser.add_argument('--start',choices=['initial','best'],default='initial')
 parser.add_argument('--check-gradient',action='store_true')
 args=parser.parse_args()
 for name in ['initial','best']:
  print(name,'Gram squared, cubic squared, max cubic entry:',actual_fg(inputs[name+'_z'],True),flush=True)
 z=inputs[args.start+'_z'].copy()
 if args.check_gradient:
  f,g=actual_fg(z);v=np.random.default_rng(439).normal(size=len(z));v/=np.linalg.norm(v);hh=1e-5
  fp=actual_fg(z+hh*v,True);fm=actual_fg(z-hh*v,True)
  fd=(fp[0]+fp[1]-fm[0]-fm[1])/(2*hh)
  print('gradient check',g@v,fd,'absolute difference',abs(g@v-fd),flush=True)
 if args.iterations:
  start=perf_counter();calls=[0]
  def cb(x):
   calls[0]+=1
   if calls[0]%10==0:print(calls[0],actual_fg(x,True),'seconds',perf_counter()-start,flush=True)
  rr=minimize(actual_fg,z,jac=True,method='L-BFGS-B',callback=cb,options={'maxiter':args.iterations,'ftol':1e-13,'gtol':1e-8,'maxcor':30})
  zz=rr.x-P.T@(P@(rr.x-z0))
  print('result',rr.fun,actual_fg(zz,True),rr.message,flush=True)
  np.savez_compressed(p/'new_candidate.npz',z=zz,loss=rr.fun)
