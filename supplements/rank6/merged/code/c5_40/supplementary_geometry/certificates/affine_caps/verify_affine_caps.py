"""Verify the exact affine mean and its cap blocks independently of a solve."""
from pathlib import Path
import time,json
ROOT=Path(__file__).resolve().parent;start=time.time()
g={'__file__':str(ROOT/'exact_affine_common.py')}
exec((ROOT/'exact_affine_common.py').read_text(),g)
K,E,cols,bar,lift=g['K'],g['E'],g['cols'],g['bar'],g['lift']
cert=json.loads((ROOT/'exact_affine_certificate.json').read_text())
def decK(a):return K.new([K.dom(n,d)for n,d in a])
def decE(a):
 out=E.zero
 for c in a:out=out*g['u']+lift(decK(c))
 return out
x=[decE(a)for a in cert['x']]
phi=[decE(a)for a in cert['normal_witness']]
total_phi=[decE(a)for a in cert['total_cap_witness']]
assert all(bar(a)==a for a in x+phi+total_phi)
assert g['barK'](g['X'])==g['X'] and bar(g['v'])==1/g['v']
assert all(g['barK'](w)==w and w for w in g['weights'])
print('Real coefficient and field-conjugation checks exact.',flush=True)
mat=[]
for n in cert['rows']:
 rr=g['row'](n%233)
 rr=[(a+bar(a))/2 for a in rr]if n<233 else[(a-bar(a))/lift(2*g['I'])for a in rr]
 mat.append(rr)
mean=dict(x=x,mat=mat,weights=g['weights'],normal_solution=phi)
q=g['q'];s5=g['s5'];invD=g['invD'];z=K.unit
keys=set().union(*(col.keys()for col in cols));tensor={}
for key in keys:
 vals=[sum((x[i]*lift(cols[i].get(key,[K.zero]*5)[h])for i in range(50)),E.zero)for h in range(5)]
 if any(vals):tensor[key]=vals
print('mean entries',len(tensor)*5,'elapsed',time.time()-start,flush=True)
zero=[E.zero]*5;raw=lambda r,s,t,u,h:tensor.get((r,s,t,u),zero)[h%5]
# Full selected-row normality certificate.
mat=mean['mat'];phi=mean['normal_solution'];weights=mean['weights']
for i in range(50):assert lift(weights[i])*x[i]==sum((mat[j][i]*phi[j]for j in range(39)),E.zero)
print('normality exact',time.time()-start,flush=True)
# All233complex affinecap equations, computed directly on the tensor.
for s in range(8):
 for u in range(8):
  yy=lift(-invD)if s==u else E.zero
  assert sum((raw(r,s,r,u,0)for r in range(8)),E.zero)==yy
  assert sum((raw(s,r,u,r,0)for r in range(8)),E.zero)==yy
print('partialtraces exact',flush=True)
for a in range(5):
 for b in range(5):
  for r in range(0,8,2):
   left=sum((g['capco'](a,b,h,u)*raw(r,r^1,u^1,u,h-b)for h in range(5)for u in range(8)),E.zero)
   k=(a+b)%5;right=(g['Rs'][r][a][-b%5]-lift(invD*q**(-2*k*k%5)))*lift(q**(2*b*b%5))
   assert left==right,(a,b,r)
print('100vectorcap equations exact',time.time()-start,flush=True)
for k in range(5):
 left=sum((g['trco'](k,b,r,s)*raw(r,s,s,r,k-2*b)for b in range(5)for r in range(8)for s in range(8)),E.zero)
 rowloss=sum((bar(g['j2'](k,i,r))*bar(g['Rs'][r][j][i])*g['j2'](k,j,r)for r in range(8)for i in range(5)for j in range(5)),E.zero)
 right=8*sum((bar(g['Rs'][r][j][j])for r in range(8)for j in range(5)),E.zero)-lift(40*invD*q**(-2*k*k%5))-lift(5*invD)*rowloss
 assert left==right,k
print('fivevertextraces exact',time.time()-start,flush=True)
# InfinitesimalSp1^4 invariance, using iσx and realiσy generators.
for typ in range(4):
 for generator in [0,1]:
  deriv={}
  for key,vals in tensor.items():
   for leg,idx in enumerate(key):
    if idx//2!=typ:continue
    other=list(key);other[leg]^=1;other=tuple(other)
    # leftaction matrix entry[new,old], upperU andlowerconjU.
    if generator==0:co=lift(g['I']*(1 if leg<2 else-1))
    else:co=E(-1 if idx%2==0 else 1)
    if other not in deriv:deriv[other]=[E.zero]*5
    deriv[other]=[a+co*b for a,b in zip(deriv[other],vals)]
  assert not any(a for vals in deriv.values()for a in vals),(typ,generator)
print('Sp1^4 invariance exact',time.time()-start,flush=True)
cap=[]
for h in range(5):
 M=[[sum((raw(r,s,r,s,h)for r in [2*j,2*j+1]for s in [2*k,2*k+1]),E.zero)/2 for k in range(4)]for j in range(4)]
 for j in range(4):
  for k in range(4):
   val=sum((bar(M[a][j])*M[a][k]for a in range(4)),E.zero)
   target=lift(K(int(j==k))/5-(2*invD if h==0 else K.zero))
   assert val==target,(h,j,k)
 cap.append(M)
print('allfive4x4capGrams exact',time.time()-start,flush=True)
alpha=1-K(2)/s5
assert all(cap[0][j][k]==lift(alpha-(K.one/s5 if k==(j^1)else K.zero))for j in range(4)for k in range(4))
# One exact affine functional saturates all20capvectors simultaneously.
ell=[]
for col in cols:
 val=E.zero
 for h in range(5):
  for j in range(4):
   for k in range(4):
    ck=sum((col.get((r,s,r,s),g['zero'])[h]for r in [2*j,2*j+1]for s in [2*k,2*k+1]),K.zero)/2
    val+=bar(cap[h][j][k])*lift(ck)
 ell.append((val+bar(val))/2)
assert all(sum((mat[j][i]*total_phi[j]for j in range(39)),E.zero)==ell[i]for i in range(50))
assert sum((total_phi[j]*mat[j][-1]for j in range(39)),E.zero)==lift(4-8*invD)
print('Exact all-cap saturation functional: value4−8/d.',flush=True)
for j in range(4):
 crossed=sum((raw(r,s,s,r,0)for r in [2*j,2*j+1]for s in [2*j,2*j+1]),E.zero)
 sigma=1 if j<2 else-1
 expected=lift(1-K(2)/s5+sigma*g['I']*(s5-2)/(z**5+z**-5))
 assert crossed==expected
print('Allfour crossedtrace radicals exact.',flush=True)
print('VERIFIED: affine mean, fullcapGram saturation certificate, andcrossedtraces.',time.time()-start,flush=True)
