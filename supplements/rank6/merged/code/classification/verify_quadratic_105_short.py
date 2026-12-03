"""Exact exclusion of the short discriminant-105 four- and five-row levels."""
from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import gcd,lcm
from verify_quadratic_tenth import frame
from verify_quadratic_120 import qgroups,integral_ch,rational_mean

def inputs105():
 for profile in [(4,4,5,5)]:
  s=F(1,10);freq=Counter(profile);fs=tuple(sorted(freq,key=lambda f:len(frame.groups(f,freq[f]))))
  for gs,(h,v,shift) in frame.search(profile)[1]:
   Q=frame.dot(v,v)
   for k in (1,2):
    u=k;L=k/s
    if L/Q%1!=shift or 105*u*u!=L*L+4/(s*Q):continue
    yield profile,fs,gs,h,v,s,k,105,u,Q,L
def lists105(ib):
 profile,fs,gs,h,v,s,k,c,u,Q,L=ib
 low=qgroups(h,v,s,Q,L,c,u); unit=(1,0,0,0,0,0);B=tuple(unit[i]+k*v[i] for i in range(6))
 blocks=[]
 for f,(dd,a,b) in zip(fs,gs):
  opts=[]
  if dd==0:
   opts=[(i,0) for i in range(-f,f+1)]
  else:
   for aa in range(-2*f,2*f+1):
    for bb in range(-2*f,2*f+1):
     if (aa-dd*bb)%2:continue
     if dd<0:
      if aa*aa+abs(dd)*bb*bb>4*f*f:continue
     elif (2*f-abs(aa))**2<dd*bb*bb:continue
     opts.append((aa,bb))
  blocks.append(opts)
 lo=lcm(*fs); W=lcm(2*lo,Q,*(i.denominator*t.denominator for i in h for t in low))
 initial={t:[int(W*i*t) for i in h] for t in low}
 solutions=[]
 for vals in product(*blocks):
  per=sum((lo//f)*a for f,(a,b) in zip(fs,vals))
  for x0 in (0,1):
   tau=F(x0)-F(per,lo);qq=low.get(tau)
   if not qq:continue
   filters=[]
   for (aa,bb),(f,(dd,ar,br)) in zip(vals,zip(fs,gs)):
    if not dd:filters.append((f,aa))
    elif dd==1:filters.extend([(2*f,aa+bb),(2*f,aa-bb)])
   filtered=[(m,n,de) for m,n,de in qq if all(integral_ch(aa,0,f,tau,n) for f,aa in filters)]
   if not filtered:continue
   base=[i for i in initial[tau]]
   for (aa,bb),f,(dd,ar,br) in zip(vals,fs,gs):
    for i in range(6):
     base[i]+=(W//(2*f))*(ar[i]*aa+abs(dd)*br[i]*bb) if dd else (W//f)*ar[i]*aa
   for m,n,de in filtered:
    rr=[a+(W//Q)*m*b for a,b in zip(base,v)]
    if any(x%W or x<0 for x in rr):continue
    x=tuple(a//W for a in rr)
    if x0 and not(x==unit or x==B):
     if de or tau not in (F(2,ff) for ff in fs):continue
    solutions.append((tau,de,m,x,vals))
 return solutions
def build(ib):
 profile,fs,gs,h,v,s,k,c,u,Q,L=ib
 gram=[]
 select=[(i,j) for i in range(6) for j in range(i+1)]
 for i,j in select:
  val=2*(h[i]+L*v[i]/2)*(h[j]+L*v[j]/2)+F(c*u*u,2)*v[i]*v[j]
  for dd,a,b in gs:
   val+=F(a[i]*a[j]+abs(dd)*b[i]*b[j],2) if dd else a[i]*a[j]
  gram.append(int(val))
 # combine algebraic pairs and use rational coordinate rows for the twist identity
 groups=[(None,0)]
 for i,(dd,a,b) in enumerate(gs):
  if dd==1:groups +=[(i,-1),(i,1)]
  else:groups +=[(i,0)]
 neq=len(groups);moments=[(i,j) for i in range(neq) for j in range(i+1)]
 b=gram+[2]+[2 if gs[i][0] not in (0,1) else 1 for i,sg in groups[1:]]+[0]*len(moments)+[0]*(neq+1)
 sols=lists105(ib)
 if not sols:raise ValueError()
 W=lcm(*(z[0].denominator for z in sols),*(2*f for f in fs))
 choices=[]
 for tau,de,m,x,vals in sols:
  y=[int(tau*W)]
  for i,sign in groups[1:]:
   aa,bb=vals[i]; f=fs[i]
   y.append((aa+sign*bb)*(W//(2*f)) if sign else aa*(W//f))
  if x[0]:
   if de:idx=[0]
   else:idx=[g for g,(i,_) in enumerate(groups) if g and F(2,fs[i])==tau]
  else:idx=[None]
  active=[f for f,(a,b) in zip(fs,vals) if a or b];den=reduce(gcd,active,0)
  if x[0]:orders=[1]
  elif de:
   orders=[r for r in range(2,c+1) if c%r==0 and (not den or all(r%p!=0 or den%p==0 for p in (3,5,7)))]
  elif den:
   order_bound=(8 if den%2==0 else 1)
   for pp in (3,5):
    if den%pp==0:order_bound*=pp*pp
   orders=[d for d in range(1,order_bound+1) if order_bound%d==0]
  else:raise AssertionError("a nonzero rational vacuum entry must meet a row or belong to induction")
  # g is fixed by a dimension-two simple on the integral rank-four frames.
  if Q==2 and x[1]>0:orders=[d for d in orders if d<=2]
  ph={(rational_mean(d),rational_mean(d//gcd(d,2))) for d in orders}
  if not ph:continue
  for pos in idx:
   sig=[int(i==pos) for i in range(neq)]
   for z,z2 in ph:
    A=[x[i]*x[j] for i,j in select]+sig+[z*y[i]*y[j]-sig[j]*W*y[i] for i,j in moments]+[z*de*yy for yy in y]+[z*de*de]
    A += [z2*x[i]*tau for i in range(6)]
    choices.append((A,(x,pos,z,tau,de)))
 # twice the integer second indicators have interval [-2,2].
 b += [u*vv for vv in v]
 choice_width=len(choices[0][0])
 for vec,lab in choices:vec.extend([0]*6)
 for i in range(6):
  for sg in ((1,) if i==0 else (-1,1)):
   col=[0]*(choice_width+6);col[choice_width-6+i]=-2*sg;col[choice_width+i]=1
   choices.append((col,(-1,i,sg)))
 b +=[1]*6
 A=[]
 for i in range(len(b)):
  mult=lcm(*(F(col[i]).denominator for col,_ in choices))
  A.append([int(col[i]*mult) for col,_ in choices]);b[i]*=mult
 return A,b,choices

CERTIFICATES={((-4, 5), 2): [-249280, 0, 0, 0, 0, 17600, 0, 0, 35200, 17600, 0, -42160, 0, 0, 0, 0, -42160, 0, 0, 0, 0, 0, -172320, 0, 0, -671, 0, 449, 0, 0, -6196, 0, 0, 0, 0, 0, 0, 0, 12392, 12392, 0, 0, 0, 0, 247840, 247840], ((1, 5), 2): [-382000, 0, -4800, 0, 0, 19200, 0, 0, 38400, 19200, 0, -37720, 0, 0, 0, 0, -37720, 0, 0, 0, 0, 0, 0, 0, 169520, 0, -738, 0, -738, 0, 0, 301, 0, 0, 0, -6004, 0, 0, 0, 0, 0, 0, 0, 0, 12008, 12008, 0, 0, 0, 0, 240160, 240160], ((1, 5), 8): [0, -5799324800, 0, -5799324800, 0, 0, -55109517600, 2677831200, 2677831200, 1311245600, 0, 601283200, 601283200, 0, 0, 0, 0, 0, 0, 0, -17158873600, 104255772000, -87240346000, -68898686000, 0, 528884725, 0, 5328811, 0, 0, 14738289, -46066925, 0, 0, 0, 0, 0, 0, 3539851900, 0, 0, 0, 0, 4271212000, 0, 0, 0, 0, 0, 85424240000, 0, 0]}
def check():
    results=[]
    for ib in inputs105():
        A,b,choices=build(ib)
        key=(tuple(row[0] for row in ib[2]),ib[9])
        cert=CERTIFICATES[key]
        assert A and len(cert)==len(b)==len(A)
        assert min(frame.dot(cert,column) for column in zip(*A))==0
        value=frame.dot(cert,b)
        results.append((len(choices),value))
        print(key,len(choices),0,value)
    assert results==[(172,-1936960),(169,-1877120),(144,-304779555200)]

if __name__=="__main__":
    check()
