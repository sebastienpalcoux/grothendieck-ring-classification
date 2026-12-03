"""Enumerate every real-variable cubic coefficient pattern exactly.

Only integer phase exponents are used in this stage. No random evaluations.
"""
from pathlib import Path
from itertools import product
from collections import defaultdict,Counter
from runpy import run_path
import pickle,time
root=Path(__file__).resolve().parents[2];out=Path(__file__).resolve().parent
source=out/'verify_near_izumi.py'
if not source.exists():source=root/'round10/classification/verify_near_izumi.py'
n=run_path(str(source));native=n['relations']
def rel(key,e):
 yield from native(key,e)
 r,s,t,u=key
 if r//2==s//2:yield(s,r,t,u),0,0
 if t//2==u//2:yield(r,s,u,t),0,0
n['real_generators'].__globals__['relations']=rel
entries=defaultdict(list);modes=[];typecounts=[]
for mode,(e,odd)in enumerate([(1,False),(1,True),(3,False),(5,False),(5,True)]):
 for orb in n['real_generators'](e):
  var=len(modes);modes.append(mode)
  seed=next(iter(orb));typecounts.append(tuple(sum(x//2==j for x in seed)for j in range(4)))
  for key,phase in orb.items():entries[key].append((var,phase))
assert len(modes)==1382
T=[(0,1,0,1),(0,0,1,-1),(1,2,0,1),(1,0,2,-1),(2,2,1,1),(2,1,2,-1)]
def patterns(j):
 tick=time.monotonic();coef=defaultdict(Counter);r=2*j;pairs=[(r,r),(r,r+1),(r+1,r+1)];terms=0
 for aa,bb,cc,sign in T:
  for q,s,t in product(range(8),repeat=3):
   LA=entries[pairs[aa]+(q,s)];LB=entries[pairs[bb]+(t^1,s)];LC=entries[pairs[cc]+(q,t)]
   cp=2 if t<4 else 10
   for (va,pa),(vb,pb),(vc,pc)in product(LA,LB,LC):
    key=tuple(sorted((va,vb,vc)));m=(modes[va]*5+modes[vb])*5+modes[vc];ph=(-pa+pb+pc+6*(t%2)-cp)%12
    coef[key][12*m+ph]+=sign;terms+=1
 print('type',j,'raw terms',terms,'monomials',len(coef),'seconds',time.monotonic()-tick,flush=True)
 unique=set();exclusive=set();nonzero=0
 for key,co in coef.items():
  pat=tuple(sorted((idx,v)for idx,v in co.items()if v))
  if pat:
   unique.add(pat);nonzero+=1
   totals=[sum(typecounts[v][i]for v in key)for i in range(4)]
   if sum(t>=6 for t in totals)==1:exclusive.add(pat)
 print('type',j,'nonzero monomials',nonzero,'unique patterns',len(unique),'seconds',time.monotonic()-tick,flush=True)
 return sorted(unique),sorted(exclusive)
if __name__=='__main__':
 allpat={};exclusive={}
 for j in range(4):allpat[j],exclusive[j]=patterns(j)
 with open(out/'all_exact_cubic_patterns.pkl','wb')as f:pickle.dump(allpat,f)
 with open(out/'exclusive_exact_cubic_patterns.pkl','wb')as f:pickle.dump(exclusive,f)
 print('all unique patterns',len(set(p for ps in allpat.values()for p in ps)),flush=True)
