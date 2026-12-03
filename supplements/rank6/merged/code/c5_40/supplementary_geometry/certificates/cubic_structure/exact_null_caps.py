"""Exact monomial description of the cap-zero homogeneous Izumi system."""
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
source=here/'verify_near_izumi.py'
if not source.exists():source=here.parents[1]/'round10/classification/verify_near_izumi.py'
n=run_path(str(source))
native=n['relations']
def relations(key,e):
 yield from native(key,e)
 r,s,t,u=key
 if r//2==s//2:yield (s,r,t,u),0,0
 if t//2==u//2:yield (r,s,u,t),0,0
n['real_generators'].__globals__['relations']=relations
counts=[sum(1 for _ in n['real_generators'](e))for e in [1,3,5]]
print('exact cap-zero orbit counts',counts,'real dimension',2*counts[0]+counts[1]+2*counts[2])
