from paths import cache_file
import numpy as np
import sympy as s
from itertools import product
from math import prod
HRW=np.array([
 [1,1,2,2,2,2,2,3,3,4],[1,1,-2,-2,-2,2,2,3,3,-4],
 [2,-2,0,0,0,5,-5,-2,2,0],[2,-2,0,-6,6,-2,2,-2,2,0],
 [2,-2,0,6,-6,-2,2,-2,2,0],[2,2,5,-2,-2,2,2,-2,-2,0],
 [2,2,-5,2,2,2,2,-2,-2,0],[3,3,-2,-2,-2,-2,-2,1,1,4],
 [3,3,2,2,2,-2,-2,1,1,-4],[4,-4,0,0,0,0,0,4,-4,0]])
def lifts():
 for a,b,c in product(range(4),repeat=3):
    if a+c>3 or b+c>3 or a+b+c>8:continue
    for sep in __import__('itertools').combinations(range(8-a-b-c+4),4):
        cuts=(-1,)+sep+(8-a-b-c+4,)
        mid=tuple(y-x-1 for x,y in zip(cuts,cuts[1:]))
        yield (3-a-c,3-b-c)+mid+(a,b,c)
def congruences(candidates,eps,primes):
 poss=np.array(candidates)
 for p in primes:
    r=min(s.sqrt_mod(3,p,all_roots=True));i=min(s.sqrt_mod(-1,p,all_roots=True))
    code=np.array([0,1,1+r,2+r,3+r,2*(1+r),i*(3+r)])%p
    Smat=(np.sign(HRW)*code[abs(HRW)])%p
    chi=Smat*np.array([pow(int(x),-1,p) for x in Smat[0]])%p
    z=poss@chi%p;k=chi[eps]
    ds=(z*z+4*k)%p
    sq=np.zeros(p,dtype=bool);y=np.arange(p);sq[y*y%p]=True
    poss=poss[np.all(sq[ds],axis=1)]
    if len(poss)==0:break
 return poss
def field_test(eps,ps):
 import pickle
 from math import isqrt
 G=None
 for v,a,b,d,mu,tt in pickle.load(open(cache_file('qt7392_rings.pkl'),'rb')):
    if (d<0)==bool(eps):
        mats=np.array(tt).reshape(6,6,6)
        G=sum(k@k.T for k in mats)
 assert G is not None
 caps=(1+isqrt(G[3,3]),isqrt(G[1,1]),2*isqrt(G[4,4]),isqrt(G[2,2]))
 print('caps',caps)
 data=np.array(list(product(*(range(k+1) for k in caps))),dtype='int64')
 branch=np.array([[1,0,0,0,0,0,0,1,0,1],[0,1,0,0,0,0,0,0,1,1],[0,0,1,1,1,1,1,1,1,1]])
 phase=(0,24,36,20,20,8,32,0,24,0)
 base=[np.where((data[:,0]>=branch[0,k]+branch[1,k]) & (data[:,1]>=branch[2,k]) &
     ((data[:,0]==0) | (phase[k] in (0,24))))[0] for k in range(10)]
 p=ps[0];ra=min(s.sqrt_mod(3,p,all_roots=True));i=min(s.sqrt_mod(-1,p,all_roots=True))
 h=min(s.sqrt_mod(14,p,all_roots=True))
 embeddings=[]
 for r,h14 in product((ra,-ra),(h,-h)):
    code=np.array([0,1,1+r,2+r,3+r,2*(1+r),i*(3+r)])%p
    Smat=(np.sign(HRW)*code[abs(HRW)])%p
    chi=Smat*np.array([pow(int(x),-1,p) for x in Smat[0]])%p
    y=(7+4*r+(2+r)*h14)%p;D0=(6+2*r)%p
    D=D0*(1+y*y)%p
    dims=data@np.array([1,1+r,y,(1+r)*y])%p
    rdata=dims[:,None]*np.array([D0*pow(int(D*dim)%p,-1,p)%p for dim in Smat[0]])%p
    embeddings.append((chi,rdata))
 cands=congruences(list(lifts()),eps,ps)
 out=[]
 for cand in cands:
    for k,idx in enumerate(base):
        good=idx
        for chi,rdata in embeddings:
            z=int(cand@chi[:,k])%p;K=int(chi[eps,k]);r=rdata[good,k]
            good=good[((z*z%p)*r*(1-r)-K*(1-2*r)**2)%p==0]
            if not len(good):break
        if not len(good):break
        # Distinct conjugate choices at b occur as a complementary pair, reflected r <-> 1-r.
        sset=set(rdata[good,k])
        if not any((1-rr)%p in sset for rr in sset):break
    else:out.append(cand.tolist())
 assert len(out)==0
 print('No integral absolute restriction survives for relative parity',eps)
if __name__=='__main__':
 for eps in (0,1):field_test(eps,[1009])
