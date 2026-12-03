import json,math,sys
from functools import lru_cache
from math import gcd,isqrt,lcm,prod
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
import numpy as np,sympy as s

from quartic_data import meta
from paths import data
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def scl(v,k):return tuple(int(t)*k for t in v)
def con(x,i):
 a,b,c,d=x;l=-1 if i&1 else 1;r=-1 if i&2 else 1
 return a,b*l,c*r,d*l*r
def add(a,b):return tuple(x+y for x,y in zip(a,b))
one=(1,0,0,0);zero=(0,0,0,0);pairs=list(combinations_with_replacement(range(6),2))
def ell(G,unit):
 order=(0,*sorted(range(1,6),key=lambda k:G[k,k]));g=G.extract(order,order)
 dat=[]
 for k in range(1,7):
    h=g[:k,:k];q=h.adjugate();dat.append((int(q[-1,-1]),[int(w) for w in q[-1,:-1]],[[int(w) for w in r] for r in q[:-1,:-1].tolist()],int(h.det()),isqrt(int(g[k-1,k-1])) if k>1 else 1))
 def rec(v):
    i=len(v)
    if i==6:yield tuple(v[order.index(j)] for j in range(6));return
    a,b,c,n,cap=dat[i];l=dot(v,b);dd=l*l+a*(n-sum(y*dot(row,v) for y,row in zip(v,c)))
    if dd<0:return
    w=isqrt(dd)
    for y in range(max(0,(-l-w+a-1)//a),min(cap,(-l+w)//a)+1):yield from rec(v+(y,))
 yield from rec(())
def obstruction(m,record,idxrec,replay=False):
 f,g,p,ds,a,b,dt,mu,tt=record
 ff=lambda x:x if x%4==1 else 4*x
 discs=(1,ff(f),ff(g),ff(f*g)); cond=lcm(*discs)
 def mul(x,y):
    a,b,c,d=x;A,B,C,D=y
    return (a*A+f*b*B+g*c*C+f*g*d*D,a*B+b*A+g*(c*D+d*C),a*C+c*A+f*(b*D+d*B),a*D+d*A+b*C+c*B)
 def integral(v,h):
    # Cases (2,5),(2,17): basis 1,r,phi,rphi; (2,3): 1,r,s,(r+rs)/2.
    a,b,c,d=v
    if g%4==1:return not any(z%h for z in (a+c,b+d,2*c,2*d))
    return not any(z%h for z in (a,b-d,c,2*d))
 pden=lcm(*(x.q for x in p));P=tuple(int(x*pden) for x in p)
 Dp=[mul(x,p) for x in ds];den=lcm(*(z.q for x in Dp for z in x),pden,4)
 P=scl(P,den//pden);dps=[tuple(int(z*den) for z in u) for u in Dp]
 G=s.Matrix(sum(v@v.T for v in np.array(tt).reshape(6,6,6)))
 grpd=next(i for i in range(1,6) if ds[i]==(1,0,0,0)); assert ds.count((1,0,0,0))==2
 mps={48960:(2,3,5),69600:(2,3,5)}[m]
 # joint first two normalized averages; also third when permitted.
 N=prod(y**(max(1,max([int(s.factorint(d).get(y,0)) for d in discs]))+(1 if y in (2,3) else 0)) for y in mps)
 def mean(k):
    ord=N//gcd(k,N)
    num=k//gcd(k,N);v=[]
    for delta in discs:
        if ord%delta:v.append(F(0));continue
        h=ord//delta
        z=F(int(s.mobius(h))*int(s.kronecker_symbol(delta,h))*int(s.kronecker_symbol(delta,num)),int(s.totient(ord)))
        v.append(z*(1 if delta%4 else 2))
    return tuple(v)
 means=[mean(k) for k in range(N)]
 tden=lcm(*(a.denominator for t in means for a in t))
 means=[tuple(int(a*tden) for a in t) for t in means]
 Sden=den*tden
 saturated={i for i,r in enumerate((1,f,g,f*g)) if i and 16*r*P[i]**2*discs[i]==den*den}
 print('case',m,idxrec,'mu',mu,'sat',saturated,'root order',N,flush=True)
 ps=[con(P,i) for i in range(4)];targetS=[]
 for u in ps:
    gap=tuple(j-k for j,k in zip(u,P)); vv=tuple((int(i==0)+4*sum(z*r*y for z,r,y in zip(dims,(1,f,g,f*g),gap))/den) for i,dims in enumerate(ds))
    assert all(v.is_Integer for v in vv);targetS.append(tuple(map(int,vv)))
 iq=tuple(den//4*z for z in one)
 central=0;columns=[]
 for x in ell(G,grpd):
    if not any(x):continue
    q=tuple(dot(x,w) for w in zip(*dps));other=[con(q,i) for i in (1,2,3)]
    adj=mul(other[0],mul(other[1],other[2])); norm=mul(q,adj)[0]
    if not integral(scl(adj,den),norm) or not all(integral(mul(t,adj),norm) for t in other):continue
    # 4 Sχ(FZ)=χ(FZ). For a complex Gaussian pair, Re / Im both algebraic integers after adding/subtracting.
    av,bv=dot(a,x),dot(b,x)
    if not integral(scl(adj,den*av),4*norm) or not integral(scl(adj,den*bv*(2 if dt==-4 else 1)),4*norm):continue
    if x[0] and q not in [*ps,iq]:continue
    if x[0] and q in ps and x!=targetS[ps.index(q)]:continue
    central+=1; tw1=bool(x[0]);tw2=bool(x[grpd]);is2=bool(av or bv)
    if tw1:order=1
    elif tw2:order=2
    elif is2:order=N&-N
    else:order=N
    forces=any(q[i] for i in saturated)
    if forces:order=gcd(order,math.gcd(*(discs[i] for i in saturated if q[i])))
    inds=[k for k in range(0,N,N//order) if not(forces and k==0 and not tw1)]
    ts={(means[k],means[2*k%N],means[3*k%N]) for k in inds}
    if not(tw1 or tw2 or forces):ts.add((zero,zero,zero))
    v0=[Sden*x[i]*x[j] for i,j in pairs]
    for t1,t2,t3 in ts:
        v=v0.copy()
        for tw in (t1,t2,t3):
            h=mul(q,tw);v.extend(k*z for k in x for z in h)
        for u in other:
            h=mul(u,t1);v.extend(k*z for k in x for z in h)
        h=add(scl(t1,(den//4)*av),scl(one,-Sden*int(x[0] and q==iq)))
        v.extend(k*z for k in x for z in h)
        columns.append(v)
 A=np.array(columns,dtype=np.int64);target=np.zeros(A.shape[1],dtype=np.int64)
 target[:21]=[int(G[i,j])*Sden for i,j in pairs]
 target[21]=Sden;target[45]=Sden;target[45+4*grpd]=Sden;target[69]=Sden
 for j,vv in enumerate(targetS[1:]):
    for i,z in enumerate(vv):target[93+24*j+4*i]=Sden*z
 # Third-indicator traces rational after projection, and must vanish if [X²:X*]=0.
 nt=np.array(tt).reshape(6,6,6)
 dual=[next(j for j in range(6) if nt[i,j,0]) for i in range(6)]
 has0=[i for i in range(1,6) if nt[i,i,dual[i]]==0]
 third=[i for i in range(69,93) if (i-69)%4 or (i-69)//4 in [0,grpd,*has0]]
 base=list(range(45))+[i for i in range(45,69) if (i-45)%4 or (i-45)//4 in [0,grpd]]+third+list(range(93,len(target)))
 print('central',central,'columns',len(columns),'thirdzero',has0,flush=True)
 rows = json.load(open(data(f'v4_{m}_{idxrec}.json')))
 signatures=set(product(*([(1,) if i in (0,grpd) else (0,) if dual[i]!=i else (-1,1) for i in range(6)])))
 assert len(rows)==len(signatures) and {tuple(sig) for sig,_ in rows}==signatures
 for sig,ray in rows:
     tar=target.copy()
     if sig:
         for i,j in enumerate(sig):tar[45+4*i]=Sden*j
     rr=np.zeros(A.shape[1],dtype=np.int64)
     assert set(map(int,ray)).issubset(set(base)|set(range(45,69)))
     for i,v in ray.items():rr[int(i)]=v
     assert max(int(abs(A).max()),int(abs(tar).max()))*sum(abs(int(v))for v in rr)<2**62
     assert np.min(A@rr)>=0 and tar@rr<0
 assert len(rows) in (4,16)
 print('Exact integer separators verified for all',len(rows),'signatures.')
if __name__=='__main__':
 for m,indices in ((48960,(2,3)),(69600,(0,1,2,3))):
    for i,r in enumerate(meta(m)):
        if i in indices:obstruction(m,r,i)
