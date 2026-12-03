"""Exact transitive A5 stabilizer and the second six-point A6 action.

Only two 9-variable exact intertwiners are solved.  All group claims below
are finite permutation calculations; all matrix stabilizer claims use
rational arithmetic over Q(sqrt(5)).
"""
from itertools import permutations
from pathlib import Path
import json
from sympy.polys.matrices import DomainMatrix
from exact_cap_completion_model import G,K,T,Ts,blocks,Os,perms
z=K.zero;o=K.one
I3=DomainMatrix.eye(3,K).to_dense();I18=DomainMatrix.eye(18,K).to_dense()
tr=lambda A:sum((A.rep.getitem(i,i)for i in range(A.shape[0])),z)
unit=[DomainMatrix.from_list_flat([o if k==i else z for k in range(9)],(3,3),K)for i in range(9)]

def transport(perm):
 c=[I3]+[blocks[perm[0],perm[i]]*(K(9)/K(2))for i in range(1,6)]
 rows=[]
 for i in range(1,6):
  for j in range(i+1,6):
   A=c[i]*blocks[perm[i],perm[j]]*c[j].transpose();B=blocks[i,j]
   matrices=[A*U-U*B for U in unit]
   rows.extend([[X.rep.getitem(a,b)for X in matrices]for a in range(3)for b in range(3)])
 C=DomainMatrix.from_list_flat([x for row in rows for x in row],(len(rows),9),K)
 N=C.nullspace().to_dense();assert N.shape==(1,9)
 M=DomainMatrix.from_list_flat(N.to_list()[0],(3,3),K)
 # Normalize one nonzero coefficient to control rational sizes.
 lead=next(x for x in M.to_list_flat()if x!=z)
 M=M*(o/lead)
 scale=tr(M.transpose()*M)/K(3)
 assert(M.transpose()*M-I3*scale).is_zero_matrix
 O=DomainMatrix.zeros((18,18),K).to_dense();values=[z]*324
 for i in range(6):
  B=c[i].transpose()*M
  for a in range(3):
   for b in range(3):values[(3*perm[i]+a)*18+3*i+b]=B.rep.getitem(a,b)
 O=DomainMatrix.from_list_flat(values,(18,18),K)
 assert(O.transpose()*O-I18*scale).is_zero_matrix
 assert(O.transpose()*G*O-G*scale).is_zero_matrix
 return O,scale

compose=lambda a,b:tuple(a[b[i]]for i in range(6))
e=tuple(range(6))
def closure(gens):
 S={e};todo=[e]
 while todo:
  a=todo.pop()
  for g in gens:
   b=compose(a,g)
   if b not in S:S.add(b);todo.append(b)
 return S

g=(0,2,5,4,1,3);h=(1,0,2,5,4,3)
S=closure([g,h]);assert len(S)==60 and {p[0]for p in S}==set(range(6))
full=closure([g,h,perms[1]]);assert len(full)==360
# Exact class sizes identify the stabilizer as A5, rather than relying on
# a numerical group-name routine.
inverse=lambda p:tuple(p.index(i)for i in range(6))
classes=[];remaining=set(S)
while remaining:
 a=next(iter(remaining));C={compose(compose(p,a),inverse(p))for p in S}
 classes.append(len(C));remaining-=C
assert sorted(classes)==[1,12,12,15,20]
acts=[];relations=[]
for perm in [g,h]:
 O,scale=transport(perm)
 assert(O*T*O.transpose()-T*scale).is_zero_matrix
 action=[]
 for X in Ts:
  Y=O*X*O.transpose()
  matches=[i for i,Z in enumerate(Ts)if(Y-Z*scale).is_zero_matrix]
  assert len(matches)==1
  action.append(matches[0])
 acts.append(tuple(action));relations.append((O,scale))
 print('Exact seed stabilizer',perm,'induced second action',action,flush=True)
# The known third generator acts without any extra linear solve.
O=Os[1];action=[]
for X in Ts:
 Y=O*X*O.transpose();matches=[i for i,Z in enumerate(Ts)if(Y-Z).is_zero_matrix]
 assert len(matches)==1;action.append(matches[0])
acts.append(tuple(action))
assert len(closure(acts))==360
print('PASS: transitive A5 seed stabilizer; inequivalent six-point A6 actions verified.')
Path(__file__).with_suffix('.json').write_text(json.dumps({'generators':[g,h,perms[1]],'second_action':acts,
 'stabilizer_order':60,'stabilizer_classes':sorted(classes),'full_action_order':360},indent=2)+'\n')
