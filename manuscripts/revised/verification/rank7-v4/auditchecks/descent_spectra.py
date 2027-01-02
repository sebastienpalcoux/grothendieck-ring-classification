"""Audit §12.6 after the bases, using reciprocal weights in units of 1/k.
No cached result files. Baseline functions only supply inputs and comparison.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from descent_bases import *
from collections import defaultdict
@lru_cache(maxsize=20000)
def fillings(k,s,slots,even,mx=None):
    # Largest allowed mass first. The returned codegrees are increasing.
    if not slots:return ((),) if s==0 else ()
    if s<slots:return ()
    if mx is None:mx=k//(4 if even else 2)
    if s>slots*mx:return ()
    z=k//2 if even else k
    if slots==1:return ((k//s,),) if z%s==0 else ()
    out=[]
    for v in divs(z):
        if v>mx or v+slots-1>s:break
        if slots*v>=s:
            out.extend((k//v,)+f for f in fillings(k,s-v,slots-1,even,v))
    return tuple(out)
@cache
def discs(g):
    def fundamental(d):
        if d%4!=1:
            if d%4 or d//4%4 not in (2,3):return False
            d//=4
        return d!=1 and all(e==1 for p,e in factor(abs(d)))
    return {1}|{abs(q) for d in divs(2*g) if d<=g for q in (d,-d) if fundamental(q)}
def regular(c,B,P,S):
    z=prod(c*B[i] for i,r in P)*prod(S)
    opts={1,c} if len(P[1:])!=len(set(P[1:])) else {1}
    for g,m in Counter(S).items():
        if m>=4:return True
        if m>=2:opts={d*q for d in opts for q in discs(g)}
    return any(square(d*z) for d in opts)
@lru_cache(maxsize=6000)
def pool(c,T1,b,n,be,k):
    T,B,C,F=tables(c,T1,b)
    out=[]
    for i in range(1,n):
        for r in divs(k):
            mass=r*C[i]
            if mass>=k:break
            if r*be%B[i]:continue
            h=k//r
            if h*h*B[i]%c:continue
            cost=(T[i]-2)*r*r*(b//B[i])
            out.append((i,r,mass,cost,r*F[i]%k,(h*B[i]*C[i])%c))
    return out
def find(f,base,signed=None):
    n,e,q,k=base
    c,t,b=f.c,f.T[1],f.b
    T,B,C,F=tables(c,t,b)
    A=(e,1) if signed is None else (n,q)
    i,r=A
    S=q*C[n]
    D=(T[n]-2)*q*q*(b//B[n])
    z=b*k*k
    def cost(rows):
        return sum((T[j]-2)*l*l*(b//B[j]) for j,l in rows)
    def moment(rows,a):
        return sum(l*C[j]*(T[j]-2)*T[j]**a for j,l in rows)
    def odd(rows):return sorted(p for p in rows if B[p[0]]*(k//p[1])%2)
    def distinct(rows):
        return all((k//v)*B[x]*C[x]>=2*c for (x,v),m in Counter(rows[1:]).items() if m==1)
    if signed is None:
        oddstatic=()
        budget=min(gcd(c,4)*z,4*z-2*c*D)//c-cost((A,))
    else:
        sp,st=signed
        if not regular(c,B,sp,st) or not distinct(sp) or moment(sp,1)%k:return
        budget=min(gcd(c,2)*z//c,(4*z-c*cost(sp))//(2*c))-D
        oddstatic=tuple(v for v in st if v%2)
    if budget<0:return
    target=k-C[i]*r-sum(k//g for g in oddstatic)
    if target<=0:return
    weight=(-F[i]*r)%k
    def supp():
        if signed is not None and weight==0:yield (),0
        byres=defaultdict(list)
        for j,l,m,a,v,h in pool(c,t,b,n,B[e],k):
            if a>budget or m>target:continue
            item=(j,l)
            if v==weight and not h and (signed is not None or c>12 or j>1):
                yield (item,),m
            if len(oddstatic)>=2:continue
            byres[v].append((item,m,a,h))
            if c<=12 and j<2 and signed is None:continue
            for p,y,u,g in byres.get((weight-v)%k,()):
                if m+y>target or u+a>budget or ((g or h) and p!=item):continue
                yield (p,item),m+y
    for extra,mass in supp():
        P=(A,)+extra
        slots=5-2*len(extra)-len(oddstatic)
        if slots<0:continue
        if signed is None:
            if C[e]+mass<=S or F[e]*prod(T[e]-T[j] for j,l in extra)%k:continue
        else:
            if odd(P)!=odd(sp) or not distinct(P):continue
            if t%2 and sum(j%3!=0 for j,u in P)!=sum(j%3!=0 for j,u in sp):continue
            diff=moment(P,0)-moment(sp,0)
            if diff<0 or diff%(4*k) or (moment(P,1)-moment(sp,1))%(2*k):continue
        for V in fillings(k,target-mass,slots,signed is not None):
            R=tuple(sorted(V+oddstatic))
            if signed is None and R[0]==2 and k!=2*S:continue
            if (signed is not None or len(extra)>1) and not regular(c,B,P,R):continue
            yield P,R
def last(f,data,sp,rp):
    n,e,q,k=data
    T,B,C,F=tables(f.c,f.T[1],f.b)
    # Ceil(2/sqrt(B)) from the integer norm lower bound, and the three
    # separate lower bounds for Q imposed against Cauchy--Schwarz.
    u=Q(C[e],k)
    if q*C[n]+sum(y*(next(a for a in (1,2) if a*a*B[i]>=4)-C[i])
                  for i,y in sp[0][1:])>C[e]:return False
    L=Q(sum((C[i]*r)**2 for i,r in rp[0])+2*sum((k//v)**2 for v in rp[1]),k*k)
    for a in (Q(1,7)-2*u,3*L-1-u,1-4*(1-u)+2*(1-u)**2/(1-L)):
        if a>u and (a-u)**2>6*u*(1-u):return False
    return True
def run(inputs):
    counts=[Counter(),Counter()]
    final=[]
    for f,t,b,BS in inputs:
        for w,ds in enumerate(BS):
            num=counts[w]
            for base in sorted(ds):
                num['bases']+=1
                x=list(find(f,base))
                y=list(ref.signed_spectra(f,base))
                assert sorted(x)==sorted(y),(f.c,base,x,y)
                num['signed']+=len(x)
                for sp in x:
                    j=list(find(f,base,sp))
                    h=list(ref.ordinary_spectra(f,base,sp))
                    assert sorted(j)==sorted(h),(f.c,base,sp,j,h)
                    num['both']+=len(j)
                    for rp in j:
                        ok=last(f,base,sp,rp)
                        assert ok==ref.moments_test(f,base,sp,rp)
                        if ok:
                            num['last']+=1
                            final.append((f,base,sp,rp))
        if f.c<=13:print('Through c=',f.c,[dict(u) for u in counts],flush=True)
    print('§12.6 complete spectra',[dict(u) for u in counts])
    assert [[v[k] for k in ('bases','signed','both','last')] for v in counts]==[[136778,5219,164,27],[6623,729,4,0]]
    return final
def from_bases():
    for f,t,b in fields():
        yield f,t,b,base_sets(f.c,t,b)
if __name__=='__main__':run(from_bases())
