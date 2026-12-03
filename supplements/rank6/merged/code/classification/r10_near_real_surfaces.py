from r10_near_cyclic_surfaces import *
@cache
def modularcolumn(k,n,label):
 if n==0:return tuple(O if j==label else Z for j in range(18))
 if n<0:return modularcolumn(-k,-n,label)
 q,r=divmod(k,n);v=modularcolumn(n,-r,label)
 return tuple(mul(roots[(q*t)%30],plus(mul(a,b) for a,b in zip(row,v))) for t,row in zip(tw,S))
@cache
def traced(h,sig):
 po=2-2*h-len(sig);m=sum(q for q,j in sig);assert int(m)==m
 ts=[modularcolumn(q.numerator,q.denominator,j) for q,j in sig];v=[O]*18
 for t in ts:v=[mul(x,y) for x,y in zip(v,t)]
 return plus(mul(mul(a,power(b,abs(po))),roots[(-int(m)*u)%30]) for a,b,u in zip(v,Sfirst if po>=0 else Sinv,tw))
def powcol(N,g,labs,cols,a):
 d=gcd(N,a);n=N//d;sig=[]
 for j,c in zip(labs,cols):
  k=gcd(j,d);v=0 if n==1 else (pow(a//d,-1,n)*(j//k))%n
  if v or c:sig.extend([(Q(v,n),c)]*k)
 h2=1+Q(g-1,n)-sum((1-Q(1,q.denominator))/2 for q,c in sig)
 assert int(h2)==h2;return int(h2),tuple(sorted(sig))
def run(N,g,labs,cols):
 ds=[d for d in range(1,N+1) if not N%d]
 traces=[traced(*powcol(N,g,labs,cols,d)) for d in ds]
 # At a power φ^d, all the λ character sums are exact in Q(ζ_30).
 vals=[]
 for d,t in zip(ds,traces):
  m=N//d;e=gcd(m,30);v=charcoeff(t,e)
  vals.append((m,e,v))
  for k in range(2,m):
   if gcd(k,m)!=1:continue
   what=traced(*powcol(N,g,labs,cols,d*k))
   want=plus(mul(mk([a.numerator],a.denominator),roots[(k*i*30//e)%30]) for i,a in enumerate(v))
   assert want==what,('Galois',g,N,labs,cols,d,k)
 odd=sum(gcd(j,N) for j,c in zip(labs,cols) if c==4)%2
 for k in range(N):
  mult=sum(Q(a*ram(m,m//e*j-k),N) for m,e,f in vals for j,a in enumerate(f))
  assert mult.denominator==1 and mult>=0,('bad mult',g,N,labs,cols,k,mult)
  if odd and mult%2:print('FAIL ODD',g,N,labs,cols,k,mult,flush=True);return False
 return True
if __name__=='__main__':
 import sys
 G=int(sys.argv[1]) if len(sys.argv)>1 else 5; count=Counter();bad=Counter()
 for g,n,h,ls in signatures(G):
  # Cover by y^n=product(x−p_j)^j with all branch points on the real circle (h=0).
  if h:continue
  for i in set(ls):
   ii=ls.index(i)
   for sel in [(),(ii,)]:
    for j in [None]+[k for k in range(len(ls)) if k!=ii and ls.index(ls[k])==k]:
     cols=[0]*len(ls)
     for p in sel:cols[p]=4
     if j is not None:cols[j]=1
     if not any(cols):continue
     if not run(n,g,ls,cols):bad[g]+=1
     count[g]+=1
 print('checked',dict(count),'fail parity',dict(bad))
