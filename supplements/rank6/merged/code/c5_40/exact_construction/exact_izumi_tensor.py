"""Construct the complete exact C5+40 Izumi tensor from sparse mode data.

Coefficient basis: r^a s^b h^c i^d t^e x^f, index a+2b+4c+8d+16e+32f.
Relations r²=5,s²=3,h²=(r-2)/15,i²=-1,t²=10+2r,
x²=(-120+60r+s(3r-5)t)/480.  The real generators r,s,h,t,x are positive.

This portable constructor uses exact rational arithmetic only.
Its two position files can be regenerated from the printed orbit tables.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import json
import numpy as np
ZERO=(F(0),)*64

def basis(k):
 a=list(ZERO);a[k]=F(1);return tuple(a)
ONE=basis(0);r=basis(1);s=basis(2);h=basis(4);im=basis(8);t=basis(16);x=basis(32)

def add(a,b):return tuple(u+v for u,v in zip(a,b))
def scale(a,c):return tuple(u*c for u in a)
def conj(a):return tuple(-u if k&8 else u for k,u in enumerate(a))

@lru_cache(None)
def monomial(exponents):
 e=list(exponents)
 j=next((j for j in range(5,-1,-1)if e[j]>=2),None)
 if j is None:return {sum(v<<j for j,v in enumerate(e)):F(1)}
 e[j]-=2
 if j==5:terms=[(F(-1,4),()),(F(1,8),(0,)),(F(1,160),(0,1,4)),(F(-1,96),(1,4))]
 elif j==4:terms=[(F(10),()),(F(2),(0,))]
 elif j==3:terms=[(F(-1),())]
 elif j==2:terms=[(F(-2,15),()),(F(1,15),(0,))]
 elif j==1:terms=[(F(3),())]
 else:terms=[(F(5),())]
 out={}
 for c,inc in terms:
  ee=e.copy()
  for k in inc:ee[k]+=1
  for k,v in monomial(tuple(ee)).items():out[k]=out.get(k,F(0))+c*v
 return {k:v for k,v in out.items()if v}

products=[[monomial(tuple(((a>>j)&1)+((b>>j)&1)for j in range(6)))for b in range(64)]for a in range(64)]
@lru_cache(None)
def mul(a,b):
 out=[F(0)]*64
 for i,u in enumerate(a):
  if not u:continue
  for j,v in enumerate(b):
   if not v:continue
   uv=u*v
   for k,w in products[i][j].items():out[k]+=uv*w
 return tuple(out)

def power(a,n):
 assert n>=0
 out=ONE
 while n:
  if n&1:out=mul(out,a)
  a=mul(a,a);n//=2
 return out

phi=scale(add(ONE,r),F(1,2));invphi=scale(add(r,scale(ONE,-1)),F(1,2))
xi=scale(add(ONE,mul(im,s)),F(1,2));zeta12=scale(add(s,im),F(1,2))
q=scale(add(add(r,scale(ONE,-1)),mul(im,t)),F(1,4))
sqrtphi=mul(mul(power(phi,2),mul(r,s)),h)
assert power(q,5)==ONE and power(xi,6)==ONE and power(zeta12,12)==ONE
assert mul(sqrtphi,sqrtphi)==phi
qp=[power(q,k)for k in range(5)]
qpow=lambda n:qp[n%5]
invroot5=scale(r,F(1,5))
c=[xi]*4+[conj(xi)]*4
# beta is the smallest e=5 odd coefficient magnitude; x is the smallest e=1.
yfactor=scale(add(mul(mul(s,add(r,ONE)),t),add(scale(r,-4),scale(ONE,-8))),F(1,8))
beta=mul(x,mul(yfactor,invphi))

# Load exact zero-group data.  Its first16 basis positions embed unchanged.
g0_path=Path(__file__).with_name('exact_izumi_g0.json')
g0=json.loads(g0_path.read_text())
v0=[tuple(F(a)for a in row)+(F(0),)*48 for row in g0['values']]
i0=np.array(g0['indices'],int)
b0=np.empty((8,8,8,8),object)
for key in np.ndindex(b0.shape):b0[key]=v0[i0[key]]

shape_values=[ZERO]
for k in range(5):
 amp=power(sqrtphi,k)
 for ell in range(12):shape_values.append(mul(amp,power(zeta12,ell)))
mode_path=Path(__file__).with_name('exact_izumi_mode_indices.json')
mode_data=json.loads(mode_path.read_text());odd_indices=np.array(mode_data['odd_indices'],int)

# Index rotation from Izumi8.15. Its eigenvalues are xi, -1, xi^{-1}.
def rotation(key):
 rr,ss,tt,uu=key
 return (ss,tt^1,rr^1,uu),scale(c[uu],-(-1)**(rr+tt))

even=[]
for exponent in [1,3,5]:
 lam=power(xi,exponent);li=conj(lam);li2=mul(li,li)
 # (1/3)/f_e(0); f1(0)=f5(0)=(1+1/r)/3, f3(0)=(1-2/r)/3.
 factor=add(scale(ONE,5),scale(r,2))if exponent==3 else scale(add(scale(ONE,5),scale(r,-1)),F(1,4))
 arr=np.empty(b0.shape,object)
 for key in np.ndindex(b0.shape):
  k1,p1=rotation(key);k2,p2=rotation(k1)
  total=add(b0[key],mul(mul(li,p1),b0[k1]))
  total=add(total,mul(mul(li2,mul(p1,p2)),b0[k2]))
  arr[key]=mul(factor,total)
 even.append(arr)

# Canonical group Gaussian modes, matching actual_b_mode_probe.py exactly.
R=[[mul(scale(qpow(i*j-2*i*i),F(1,5)),r)for j in range(5)]for i in range(5)]
modeF=[]
for exponent,odd in [(1,0),(1,1),(3,0),(5,0),(5,1)]:
 lam=power(xi,exponent);li=conj(lam)
 w=[ZERO]*5
 if odd:w[1]=mul(im,qpow(-1));w[4]=scale(w[1],-1)
 else:w[0]=ONE
 u=[];v=[]
 for i in range(5):
  total=ZERO
  for j in range(5):total=add(total,mul(R[i][j],w[j]))
  u.append(mul(li,total))
 for i in range(5):
  total=ZERO
  for j in range(5):total=add(total,mul(R[i][j],u[j]))
  v.append(mul(li,total))
 modeF.append([scale(add(add(a,b),cc),F(1,3))for a,b,cc in zip(w,u,v)])

odd=[]
for idx,amplitude in zip(odd_indices,[x,beta]):
 arr=np.empty(b0.shape,object)
 for key in np.ndindex(b0.shape):arr[key]=mul(amplitude,shape_values[idx[key]])
 odd.append(arr)
mode_coeff=[even[0],odd[0],even[1],even[2],odd[1]]
values=[ZERO];value_to_id={ZERO:0};indices=np.zeros((5,8,8,8,8),int)
for g in range(5):
 for key in np.ndindex(b0.shape):
  val=ZERO
  for m in range(5):val=add(val,mul(modeF[m][g],mode_coeff[m][key]))
  if val not in value_to_id:value_to_id[val]=len(values);values.append(val)
  indices[(g,)+key]=value_to_id[val]
print('Exact full tensor constructed:',len(values),'distinct values;',np.count_nonzero(indices),'nonzero entries.',flush=True)
assert all(values[indices[(0,)+key]]==b0[key]for key in np.ndindex(b0.shape))
report={'basis':'r^a s^b h^c i^d t^e x^f; index=a+2b+4c+8d+16e+32f',
 'relations':{'r2':'5','s2':'3','h2':'(r-2)/15','i2':'-1','t2':'10+2r','x2':'(-120+60r+s(3r-5)t)/480'},
 'embedding':'r,s,h,t,x positive; i has positive imaginary part',
 'values':[[str(a)for a in row]for row in values],'indices':indices.tolist(),
 'scope':'Exact tensor regenerated from finite orbit data. Independent verification is supplied separately.'}
Path(__file__).with_suffix('.json').write_text(json.dumps(report,separators=(',',':'))+'\n')
print('Exported exact_izumi_tensor.json.',flush=True)
