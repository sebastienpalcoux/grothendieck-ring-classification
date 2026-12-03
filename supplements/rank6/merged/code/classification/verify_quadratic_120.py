"""Check both residual large-dimension field-120 frames with exact integer certificates."""
from itertools import product,combinations_with_replacement
from math import isqrt,lcm,gcd
from functools import reduce
from functools import cache
from fractions import Fraction as F
from verify_quadratic_tenth import frame
from collections import defaultdict,Counter
def inputs():
 for profile,k,c,u in [((3,3,5,24),2,120,2),((3,4,5,8),2,120,2)]:
  s=1-sum(F(1,i) for i in profile)
  freq=Counter(profile); fs=tuple(sorted(freq,key=lambda f:len(frame.groups(f,freq[f]))))
  for gs,(h,v,shift) in frame.search(profile)[1]:
   Q=frame.dot(v,v);L=k/s
   if L/Q%1!=shift or c*u*u!=L*L+4/(s*Q):continue
   if sum(d==1 and x==0 for d,x in zip(h,v))==3:continue
   yield profile,fs,gs,h,v,s,k,c,u,Q,L
def characters(fs,gs):
 # character values are represented by real and imaginary integral rows
 out=[]
 for f,(delta,a,b) in zip(fs,gs):
  if not delta:
   out.append((f,a,(0,)*6))
  elif delta==1:
   for sg in (-1,1):out.append((f,tuple((i+sg*j)//2 for i,j in zip(a,b)),(0,)*6))
  else:
   assert delta==-4
   for sg in (-1,1):out.append((f,tuple(i//2 for i in a),tuple(sg*j for j in b)))
 return out

def qgroups(h,v,s,Q,L,c,u):
 # tau=a/denom and m=v*x satisfy Cauchy applied to the induction Gram.
 H=lcm(*(i.denominator for i in h)); den=(s/H).denominator
 out=defaultdict(list)
 top=isqrt(int(Q*Q*(L*L+2/(s*Q))))
 for a in range(-isqrt(2*den*den),isqrt(2*den*den)+1):
  tau=F(a,den)
  for m in range(top+1):
   delta=(2*F(m,Q)-L*tau)/u  # q-q' = delta/sqrt(c)
   norm=(tau*tau-delta*delta/c)/4
   if not norm:continue
   # q>0
   if delta<0 and (tau<=0 or tau*tau*c<=delta*delta):continue
   if delta>=0 and (tau<0 and tau*tau*c>=delta*delta):continue
   if (1/norm).denominator!=1 or (tau/norm).denominator!=1:continue
   ratio_trace=tau*tau/norm-2
   if ratio_trace.denominator!=1 or abs(ratio_trace)>s*Q*c*u*u-2:continue
   out[tau].append((m,norm,delta))
 return out
def integral_ch(ac,bc,f,tau,norm):
 # norm/traces of chi/(fq) over K or K(i); if b=0 check over K.
 if not bc:
  return (ac*tau/(f*norm)).denominator==1 and (F(ac*ac,f*f)/norm).denominator==1
 raise AssertionError("the two tested frames have rational character rows")

def centered(ib):
 profile,fs,gs,h,v,s,k,c,u,Q,L=ib
 rows=characters(fs,gs)
 qg=qgroups(h,v,s,Q,L,c,u)
 blocks=[]
 for f,(delta,a,b) in zip(fs,gs):
  if delta!= -4:
   nn=1 if delta==0 else 2
   for i in range(nn):blocks.append([((z,0),) for z in range(-f,f+1)])
  else:
   blocks.append([((a,b),(a,-b)) for a in range(-f,f+1) for b in range(-f,f+1) if a*a+b*b<=f*f])
 lo=lcm(*(t[0] for t in rows));H=lcm(*(i.denominator for i in h));W=lcm(lo*H,Q)
 def mulh(t):return [int(W*t*hh) for hh in h]
 def mulv(m):return [int(W*F(m,Q)*vv) for vv in v]
 # Make sure scaling catches nonintegral intermediate fractions exactly.
 W=lcm(W, *(tau.denominator*H for tau in qg))
 hlookup={tau:mulh(tau) for tau in qg}
 vlookup={m:mulv(m) for group in qg.values() for m,n,de in group}
 lowlist=[]
 for chblocks in product(*blocks):
  cols=sum(chblocks,())
  w0=sum(a*(lo//row[0]) for (a,b),row in zip(cols,rows))
  for x0 in (0,1):
   tau=F(x0)-F(w0,lo)
   qq=qg.get(tau)
   if not qq:continue
   vals=[(m,n,de) for m,n,de in qq if all(integral_ch(a,b,row[0],tau,n) for (a,b),row in zip(cols,rows))]
   if not vals:continue
   left=[sum((a*r[j]+b*i[j])*(W//f) for (a,b),(f,r,i) in zip(cols,rows))+HH
         for j,HH in enumerate(hlookup[tau])]
   for m,n,de in vals:
    X=[y+z for y,z in zip(left,vlookup[m])]
    if any(i<0 or i%W for i in X):continue
    x=tuple(i//W for i in X)
    assert x[0]==x0 and frame.dot(x,v)==m
    # I(1) induction entries agree with normalized vacuum weights.
    if x0 and not (x==(1,0,0,0,0,0) or x==tuple(int(i==0)+k*vv for i,vv in enumerate(v))):
     if de or tau not in (2*F(1,row[0]) for row in rows):continue
    lowlist.append((tau,de,n,m,x,cols))
 return rows,lowlist

def rational_mean(d):
    # The rational mean of primitive d-th roots is mu(d)/phi(d).
    primes=[p for p in range(2,d+1) if d%p==0 and all(p%q for q in range(2,isqrt(p)+1))]
    if any(d%(p*p)==0 for p in primes):
        return F(0)
    phi=d
    for p in primes: phi=phi//p*(p-1)
    return F((-1)**len(primes),phi)
def build(ib):
 profile,fs,gs,h,v,s,k,c,u,Q,L=ib
 rows,ls=centered(ib)
 assert all(not any(row[2]) for row in rows)
 chars=[(i,) for i in range(4)]
 groups=[()]+chars
 neq=len(groups)
 ixg=[(i,j) for i in range(6) for j in range(i+1)]
 ixy=[(i,j) for i in range(neq) for j in range(i+1)]
 gram=[]
 for i,j in ixg:
  val=(2*(h[i]+L*v[i]/2)*(h[j]+L*v[j]/2)+F(c*u*u,2)*v[i]*v[j]+
   sum(a[i]*a[j]+b[i]*b[j] for f,a,b in rows))
  assert val.denominator==1
  gram.append(int(val))
 trW=lcm(*(f for f,a,b in rows),*(z[0].denominator for z in ls))
 rhs=gram+[2]+[len(z) for z in chars]+[0]*len(ixy)
 choices=[]
 for tau,de,norm,m,x,vals in ls:
  ev=[tau]+[sum(F(vals[i][0],rows[i][0]) for i in gp) for gp in chars]
  y=[int(a*trW) for a in ev]
  if x[0]:
   if de:idx=[0]
   else:idx=[g for g,gp in enumerate(groups) if g and F(2,rows[gp[0]][0])==tau]
  else:idx=[None]
  active=tuple(i for i,(a,b) in enumerate(vals) if a or b)
  den=reduce(gcd,(rows[i][0] for i in active),0)
  if x[0]:ph={F(1)}
  else:
   # Rational mean of roots supported at primes dividing den: squarefree divisors or zero.
   ph={F(1)} if den==1 else ({F(0)}|{rational_mean(d) for d in range(1,den+1) if den%d==0})
   if den==0:ph={F(-1),F(1)}
  if not ph:continue
  for pos in idx:
   sig=[int(i==pos) for i in range(neq)]
   for phase in sorted({min(ph),max(ph)}):
    a=([x[i]*x[j] for i,j in ixg]+sig+
       [phase*y[i]*y[j]-sig[j]*trW*y[i] for i,j in ixy])
    choices.append((a,(x,pos,phase,tau,de)))
 # Clear each equation with its own denominator.
 A=[]
 for i in range(len(rhs)):
  multiple=lcm(*(F(acc[i]).denominator for acc,_ in choices))
  A.append([int(acc[i]*multiple) for acc,_ in choices]);rhs[i]*=multiple
 return A,rhs,[label for x,label in choices]

CERTIFICATES={(3, 3, 5, 24): [-3233849501848800, 0, 282254289984000, 3104827729476000, -924301374796800, 1746287031859200, -2992676626075200, -157743619200000, -123961810944000, 235381913318400, -5978326563741600, 0, -1504352114534400, 0, 775662140236800, 2933087730170400, -23486082969600, 0, 0, 0, 0, 0, 0, -9196928970364800, -8257763796806400, 17847412124265600, 955840079050, 0, 48419077900, -606113170850, 0, -195659411158, -1416952732012, -518392536562, -714385005622, -212191103808, 873502248165, -306447923670, 0, -259825760714, 231746151707], (3, 4, 5, 8): [-83886151737600, 0, 0, 6827200171200, 0, 0, 0, 4954047206400, 0, 8503819084800, -75888120168000, 0, 0, -24147796723200, 18047921817600, 62233719825600, -9908094412800, 0, -14821526822400, 12199749811200, 13675699123200, -93026757888000, -166015451361600, -46689558163200, 0, 134105183798400, 25973768160, -26153910607, 2776534673, 0, 4625074385, 1903673952, -34455639672, 2408254121, 456182568, -1375108632, 5063404608, 1658847857, 0, -6081947064, -857117088]}

def check():
    counts=[]
    for ib in inputs():
        A,b,columns=build(ib)
        cert=CERTIFICATES[ib[0]]
        scores=[frame.dot(cert,col) for col in zip(*A)]
        value=frame.dot(cert,b)
        assert min(scores)==0
        counts.append((len(columns),value))
        print(ib[0],len(columns),min(scores),value)
    assert counts==[(823,-22581867963657600),(763,-125184803097600)]

def check_small_window():
    from pathlib import Path
    import json
    data=json.loads((Path(__file__).resolve().parents[1]/"rank6_atlas_crosswalk.json").read_text())
    for item in data["modeled"]+data["unresolved"]:
        N=item["N"]
        C=[[sum(d[i][k]*d[j][k] for d in N for k in range(6))
            for j in range(6)] for i in range(6)]
        P=[[sum(C[i][k]*C[k][j] for k in range(6))-240*C[i][j]+2400*(i==j)
            for j in range(6)] for i in range(6)]
        assert frame.det(P)!=0
    print("The small field-120 Pell level is absent from the dimension-303 census.")

if __name__=="__main__":
    check()
    check_small_window()
