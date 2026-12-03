"""Reconstruct all exact Izumi mode data from 136 orbit representatives.

Standard library only.  This script is independent of the expanded tensor
JSON and of numerical discovery checkpoints.  It defines every zero and
nonzero entry from the paper tables and their exact recurrences.
Use --export DIR to write exact_izumi_g0.json and exact_izumi_mode_indices.json.
Use --compare-g0 FILE --compare-modes FILE for an independent expanded-data audit.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
HERE=Path(__file__).resolve().parent
ZERO=(F(0),)*16

def basis(j):
 x=list(ZERO);x[j]=F(1);return tuple(x)
ONE=basis(0);r=basis(1);s=basis(2);h=basis(4);im=basis(8)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(x,a):return tuple(a*v for v in x)
def conj(x):return tuple(-a if j&8 else a for j,a in enumerate(x))
@lru_cache(None)
def mul(x,y):
 out=[F(0)]*16
 for i,a in enumerate(x):
  if not a:continue
  for j,b in enumerate(y):
   if not b:continue
   rr=(i&1)+(j&1);ss=((i>>1)&1)+((j>>1)&1)
   hh=((i>>2)&1)+((j>>2)&1);ii=((i>>3)&1)+((j>>3)&1)
   c=a*b*5**(rr//2)*3**(ss//2)*(-1)**(ii//2)
   k=(rr%2)+2*(ss%2)+4*(hh%2)+8*(ii%2)
   if hh==2:out[k]-=2*c/15;out[k^1]+=c*(5 if k&1 else 1)/15
   else:out[k]+=c
 return tuple(out)
def power(x,n):
 ans=ONE
 for _ in range(n):ans=mul(ans,x)
 return ans
phi=scale(add(ONE,r),F(1,2));sqrtphi=mul(mul(power(phi,2),mul(r,s)),h)
xi=scale(add(ONE,mul(im,s)),F(1,2));zeta=scale(add(s,im),F(1,2))
zp=[power(zeta,k)for k in range(12)]
c=[xi]*4+[conj(xi)]*4

def at(arr,key):
 for j in key:arr=arr[j]
 return arr

def transformations(key,kind,jphase):
 rr,ss,tt,uu=key
 yield ((tt^1,uu^1,rr^1,ss^1),scale(mul(c[rr],conj(c[tt])),(-1)**(rr+ss+tt+uu)),False)
 yield ((tt,ss^1,rr,uu^1),scale(jphase,(-1)**(ss+uu)),True)
 if kind:
  lam=xi if kind==1 else conj(xi)
  yield ((ss,tt^1,rr^1,uu),scale(mul(lam,conj(c[uu])),-(-1)**(rr+tt)),False)

REPRESENTATIVES={'A': [[[0, 0, 0, 0], 52], [[0, 0, 2, 4], 16], [[0, 0, 4, 2], 20], [[0, 0, 5, 6], 37], [[0, 0, 6, 5], 37], [[0, 1, 1, 0], 51], [[0, 1, 2, 3], 38], [[0, 1, 3, 2], 44], [[0, 1, 4, 5], 46], [[0, 1, 5, 4], 36], [[0, 1, 6, 7], 48], [[0, 1, 7, 6], 34], [[0, 2, 0, 2], 49], [[0, 2, 1, 7], 5], [[0, 2, 2, 0], 48], [[0, 2, 3, 6], 18], [[0, 2, 4, 4], 47], [[0, 2, 6, 3], 6], [[0, 3, 1, 4], 2], [[0, 3, 3, 0], 48], [[0, 3, 4, 1], 22], [[0, 3, 5, 2], 3], [[0, 3, 7, 7], 41], [[0, 4, 0, 4], 53], [[0, 4, 1, 6], 27], [[0, 4, 4, 0], 48], [[0, 4, 6, 1], 37], [[0, 4, 7, 5], 6], [[0, 5, 2, 1], 18], [[0, 5, 3, 4], 31], [[0, 5, 4, 3], 41], [[0, 5, 5, 0], 28], [[0, 5, 6, 6], 13], [[0, 6, 0, 6], 52], [[0, 6, 2, 7], 25], [[0, 6, 6, 0], 46], [[0, 6, 7, 2], 47], [[0, 7, 3, 3], 16], [[0, 7, 4, 6], 9], [[0, 7, 5, 1], 43], [[0, 7, 6, 4], 17], [[0, 7, 7, 0], 30], [[2, 0, 2, 0], 49], [[2, 0, 3, 6], 2], [[2, 0, 4, 4], 47], [[2, 0, 6, 3], 22], [[2, 0, 7, 1], 9], [[2, 1, 3, 4], 9], [[2, 1, 5, 0], 10], [[2, 1, 6, 6], 41], [[2, 2, 2, 2], 52], [[2, 2, 5, 7], 47], [[2, 2, 6, 1], 14], [[2, 2, 7, 5], 47], [[2, 3, 3, 2], 51], [[2, 3, 4, 5], 28], [[2, 3, 5, 4], 42], [[2, 3, 6, 7], 46], [[2, 3, 7, 6], 36], [[2, 4, 2, 4], 53], [[2, 4, 3, 7], 25], [[2, 4, 4, 2], 30], [[2, 4, 5, 6], 17], [[2, 4, 6, 5], 9], [[2, 4, 7, 3], 47], [[2, 5, 4, 1], 41], [[2, 5, 5, 2], 46], [[2, 6, 2, 6], 53], [[2, 6, 4, 7], 4], [[2, 6, 5, 3], 47], [[2, 6, 6, 2], 48], [[2, 7, 5, 5], 19], [[2, 7, 6, 0], 41], [[2, 7, 7, 2], 28], [[4, 0, 4, 0], 53], [[4, 0, 5, 7], 2], [[4, 0, 6, 1], 27], [[4, 1, 5, 2], 25], [[4, 1, 7, 7], 13], [[4, 2, 4, 2], 53], [[4, 2, 5, 6], 5], [[4, 2, 6, 5], 13], [[4, 2, 7, 3], 25], [[4, 4, 4, 4], 53], [[4, 4, 6, 3], 21], [[4, 5, 5, 4], 50], [[4, 5, 6, 7], 48], [[4, 5, 7, 6], 42], [[4, 6, 4, 6], 49], [[4, 6, 6, 4], 38], [[4, 6, 7, 0], 23], [[4, 7, 7, 4], 38], [[6, 0, 6, 0], 52], [[6, 0, 7, 2], 25], [[6, 1, 7, 5], 9], [[6, 2, 6, 2], 53], [[6, 2, 7, 4], 12], [[6, 4, 6, 4], 49], [[6, 6, 6, 6], 53], [[6, 7, 7, 6], 50]], 'S1': [[[0, 0, 2, 4], 40], [[0, 0, 3, 7], 43], [[0, 0, 5, 6], 35], [[0, 1, 2, 3], 4], [[0, 1, 4, 5], 32], [[0, 2, 3, 6], 48], [[0, 2, 4, 4], 27], [[0, 3, 2, 5], 39], [[0, 3, 7, 7], 27], [[0, 4, 5, 7], 42], [[0, 5, 6, 6], 15], [[2, 2, 5, 7], 27], [[2, 3, 6, 7], 26], [[2, 4, 5, 6], 21], [[2, 5, 7, 7], 40], [[4, 4, 4, 4], 54], [[4, 5, 6, 7], 30], [[6, 6, 6, 6], 60]], 'S5': [[[0, 0, 0, 0], 50], [[0, 0, 2, 4], 14], [[0, 0, 3, 7], 47], [[0, 0, 5, 6], 27], [[0, 1, 2, 3], 26], [[0, 1, 6, 7], 32], [[0, 2, 3, 6], 14], [[0, 2, 4, 4], 25], [[0, 3, 2, 5], 47], [[0, 3, 7, 7], 25], [[0, 4, 5, 7], 44], [[0, 5, 6, 6], 43], [[2, 2, 2, 2], 56], [[2, 2, 5, 7], 31], [[2, 3, 4, 5], 36], [[2, 4, 5, 6], 41], [[2, 5, 7, 7], 38], [[4, 5, 6, 7], 10]]}


def dictionaries():
 invsqrt15=scale(mul(r,s),F(1,15))
 invphi=scale(add(r,scale(ONE,-1)),F(1,2))
 amps=[h,mul(phi,h),invsqrt15,mul(invphi,invsqrt15)]
 V0=[ZERO]+[mul(a,zp[k])for a in amps for k in range(12)]
 V0.append(scale(add(scale(ONE,5),scale(r,-3)),F(1,10)))
 small=mul(im,mul(add(r,scale(ONE,-2)),invsqrt15))
 V0.extend([small,scale(small,-1)])
 real=scale(add(scale(ONE,5),scale(r,-2)),F(1,10))
 imaginary=scale(mul(im,invsqrt15),F(1,2))
 V0.extend([add(real,imaginary),add(real,scale(imaginary,-1))])
 VM=[ZERO]+[mul(power(sqrtphi,j),zp[k])for j in range(5)for k in range(12)]
 assert len(set(V0))==54 and len(set(VM))==61
 return V0,VM

def reconstruct(name,kind,values):
 result={};sizes=[]
 for rawkey,value_id in REPRESENTATIVES[name]:
  key=tuple(rawkey);assert key not in result
  current={key:values[value_id]};todo=[key]
  while todo:
   key=todo.pop();value=current[key]
   for target,phase,star in transformations(key,kind,ONE):
    value2=mul(phase,conj(value)if star else value)
    if target in current:assert current[target]==value2,(name,key,target)
    else:current[target]=value2;todo.append(target)
  assert not(set(result)&set(current))
  result.update(current);sizes.append(len(current))
 lookup={value:j for j,value in enumerate(values)}
 arr=[[[[0 for u in range(8)]for t in range(8)]for s in range(8)]for r in range(8)]
 for (rr,ss,tt,uu),value in result.items():arr[rr][ss][tt][uu]=lookup[value]
 for key in product(range(8),repeat=4):
  value=values[at(arr,key)]
  for target,phase,star in transformations(key,kind,ONE):
   assert values[at(arr,target)]==mul(phase,conj(value)if star else value)
 assert len(result)==(392 if name=='A' else 396)
 return arr,sizes

def generate_data():
 V0,VM=dictionaries()
 A,sa=reconstruct('A',0,V0)
 S1,s1=reconstruct('S1',1,VM)
 S5,s5=reconstruct('S5',5,VM)
 g0={'basis':'r^a s^b h^c i^d; index=a+2b+4c+8d',
     'relations':{'r_squared':'5','s_squared':'3','h_squared':'(r-2)/15','i_squared':'-1'},
     'embedding':'r,s,h positive; i has positive imaginary part',
     'values':[[str(a)for a in row]for row in V0],'indices':A}
 modes={'odd_indices':[S1,S5],'dictionary':'0, then (sqrt(phi))^k*zeta12^ell, k=0..4, ell=0..11'}
 return g0,modes,{'A':sa,'S1':s1,'S5':s5}

if __name__=='__main__':
 import argparse,hashlib
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--export',type=Path)
 parser.add_argument('--compare-g0',type=Path)
 parser.add_argument('--compare-modes',type=Path)
 args=parser.parse_args()
 g0,modes,sizes=generate_data()
 if args.compare_g0:
  old=json.loads(args.compare_g0.read_text())
  assert old['values']==g0['values']and old['indices']==g0['indices']
 if args.compare_modes:
  old=json.loads(args.compare_modes.read_text())
  assert old['odd_indices']==modes['odd_indices']
 if args.export:
  args.export.mkdir(parents=True,exist_ok=True)
  for name,data in [('exact_izumi_g0.json',g0),('exact_izumi_mode_indices.json',modes)]:
   (args.export/name).write_text(json.dumps(data,separators=(',',':'))+'\n')
 report={'passed':True,'arithmetic':'exact fractions in a 16-element quotient basis; no numerical input',
         'representatives':{name:len(reps)for name,reps in REPRESENTATIVES.items()},
         'nonzero_entries':{name:sum(sz)for name,sz in sizes.items()},
         'orbit_size_multisets':{name:{str(k):sz.count(k)for k in sorted(set(sz))}for name,sz in sizes.items()},
         'full_expanded_data_compared':bool(args.compare_g0 and args.compare_modes)}
 print(json.dumps(report,indent=2))
