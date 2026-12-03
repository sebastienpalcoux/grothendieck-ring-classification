"""Low-rank Deligne–Simpson constraints on the once-U torus."""
from itertools import product
from functools import cache
from math import ceil
labels=[(15,45),(30,10,50),(0,12,48,20,40)] # S, (ST)^-1, T.
@cache
def multi(n,k):
 if k==1:return [(n,)]
 return [(i,)+r for i in range(n+1) for r in multi(n-i,k-1)]
def specs():
 out=[]
 for n in range(1,8):
  for cols in product(*(multi(n,len(l)) for l in labels)):
   if sum(a*a for c in cols for a in c)>n*n+2:continue
   if sum(sum(a*v for a,v in zip(c,l)) for c,l in zip(cols,labels))%60:continue
   if n>1 and any(max(cols[i])+max(cols[j])>n for i,j in ((0,1),(1,2),(0,2))):continue
   if n>1 and any(sum(c[p] for c,p in zip(cols,ii))>n and sum(l[p] for l,p in zip(labels,ii))%60==0 for ii in product(*(range(len(l)) for l in labels))):continue
   out.append((n,*cols))
 return out
def test():
 S=specs();print('candidates',len(S))
 for k,v in enumerate(S):print(k,v)
 u=(6,6,6,3,3,2,2,2,3,3)
 rows=[sum(s[1:],()) for s in S]
 @cache
 def count(u,i):
  if not any(u):return 1
  if i==len(rows):return 0
  r=rows[i];v=u;m=0
  while min(v)>=0:
   m+=count(v,i+1);v=tuple(x-y for x,y in zip(v,r))
  return m
 for k in [1,2,4]:
  U=tuple(k*s for s in u);print('decompositions',k,count(U,0),flush=True)
if __name__=='__main__':test()

def verify_torus_data():
 from r10_near_surface_traces import S as mat,tw,roots,ns,mul,plus,Z,mk,O,Q
 import sys
 from pathlib import Path
 s=Path(__file__).resolve().parent/'source'/'classification'
 if s.is_dir():sys.path.insert(0,str(s))
 import verify_near_three_channels as old
 N=old.fusion
 diag=[sum(N[j][j][4] for j in range(18) if tw[j]==w) for w in [0,6,10,15,20,24]]
 assert diag==[8,8,12,8,12,8]
 def component(j,z):
  return plus(mul(mul(mat[z][p],mat[0][q]),mul(roots[(2*(tw[p]-tw[q]))%30],mk([N[p][q][j]]))) for p,q in product(range(18),repeat=2))
 for j in range(18):
  t=mul(component(j,0),component(j,4))
  tr=t[0];assert not any(t[1:8]) and t[8]==1
  assert tr==(1 if j==5 else -1)*N[j][j][4]
 o=old.overlaps((6,24,10,20),1)
 for j,k in product((6,24,10,20),repeat=2):assert old.positive(o[j,k])
 assert o[6,24]==(5*old.sqrt5-11)/old.field(2)
 for j in (10,20):
  o=old.overlaps((0,j),1)
  assert o[0,0]==old.field(1)/old.field(3) and o[0,j]==old.field(2)/old.field(3)
 from r10_near_real_surfaces import traced
 for sig,expected in [([4,4,2],-8),([3,3,3],20),([6,3,2],-4),([2,2,2,2],-40)]:
  assert traced(0,tuple((Q(1,n),4 if i==0 else 0) for i,n in enumerate(sig)))==mk([expected])
if __name__=='__main__':verify_torus_data()
