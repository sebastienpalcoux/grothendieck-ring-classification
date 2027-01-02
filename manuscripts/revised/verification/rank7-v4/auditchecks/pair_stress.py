"""Stress test of §15 retaining the static families and size bounds.
Omit static_options and the exceptional eliminations, the local cuts on
the moving indices and the early projection/indicator cuts. Keep the
determinant, mass, energy, step divisibilities and basic moment tests.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pair_end

from pair_sweep import *
from time import time
def loose(F,fs,fac,b):
    c=F.c
    r=1-sum(Q(1,a) for a in fs)
    u,v=r.numerator,r.denominator
    cap=10**7 if c==5 and fs==(4,5,20) else 10**5
    assert TC(c,30)[0]>cap
    for m in range(1,30):
        T,C,B=TC(c,m)
        if T>=cap:break
        t=TC(c,m+1)[0]
        if c*u*u*(t-2)*(T-2)>v*v*(2*t*T-8):break
        e=m%2 if b==1 else 1-m%2
        kstep=lcm(*(p**((j-int(B%p==0)+1)//2) for p,j in prime_parts(c)),c//gcd(c,B*C))
        E=TC(c,e)[2]
        L=lcm(*fs,*(p**((j-int(E%p==0)+1)//2) for p,j in prime_parts(c)))
        z=B//gcd(E,B)
        vC=v*C
        for k in range((vC//(kstep*u)+1)*kstep,2*cap//(B*C)+1,kstep):
            X=u*k-vC
            vv=(k*v)**2
            S=(T+2)*c*X*X
            R=(T+2)*vv-(T-2)*c*vC*vC
            if (t-2)*S>(t+2)*R:
                if X>=vC:break
                continue
            M=lcm(L,k*z)
            if (S-R)*M*M>4*c*(T+2)*vv:
                if X>=vC and S-R>4*c*(T+2)*v*v:break
                continue
            yield F,fs,fac,m,k,e,M,Q(X,k*v)
@cache
def all_C(c,e):
    return [(n,TC(c,n)[0],TC(c,n)[1]) for n in range(e,320,2)]
def nvals(c,fs,m,k,e,M,s,U):
    T,C,B=TC(c,m)
    i,j=s.numerator,s.denominator
    if U%j:return []
    if (T-2)*C*j%k:return []
    res=(2-pow(i,-1,j)*((T-2)*C*j//k))%j
    if (T-2)*C*(res-T)%k:return []
    A=i*M//j
    assert A*j==i*M and A>0
    top=2+U**5
    values=all_C(c,e)
    assert values[-1][1]>top
    result=[]
    for n,t,d in values:
        if t>top:break
        if n<=m or d%A or t%j!=res:continue
        if c*(s*s*Q(t-2,t+2)+Q(C*C,k*k)*Q(T-2,T+2))>1:break
        result.append(n)
    return result
def control():

 allrows=[]
 for F in old.conductors():
    t0=time()
    cnt=Counter()
    c=F.c
    for fs,fac,b in old.statics(F):
        d=prod(abs(t) for j,t,f in fac)
        for z in loose(F,fs,fac,b):
            cnt['loose']+=1
            _,_,_,m,k,e,M,s=z
            L=lcm(*fs,k*F.B[m])
            R,r=divmod(k*k*F.B[m]*prod(fs),c*d)
            if r:continue
            nn=nvals(c,fs,m,k,e,M,s,gcd(L*L,R*d))
            cnt['indices']+=len(nn)
            if not nn and 1/s not in LOW:continue
            cnt['union']+=1
            for n,B,z0 in direct(c,s,L,R,nn,1/s in LOW):
                assert len(fac)>1
                v=(0,)+tuple(x for x,y in z0)
                h=(Q(1),)+tuple(Q(y,B) for x,y in z0)
                t=None if n is None else Q(isqrt((TC(c,n)[0]-2)*int(B/s)),B)
                cnt['disjoint' if n is None else 'mixed']+=1
                allrows.append((c,fs,fac,m,k,e,M,s,n,t,h,v))
    print(F.c, dict(cnt), round(time()-t0,3),flush=True)
    for key,val in cnt.items(): NUM[key]+=val
 print('Expanded ranges',dict(NUM))
 assert len(allrows)==2041
 # Check strict superset using sorted rows
 def keyrow(row):
    c,fs,fac,m,k,e,M,s,n,t,h,v=row
    return c,fs,fac,m,k,e,M,s,n,t,tuple(sorted(zip(h,v)))
 ordinary={keyrow(row) for row in pair_end.rows()}
 expanded={keyrow(row) for row in allrows}
 assert len(ordinary)==745 and ordinary<expanded and len(expanded)==len(allrows)
 more=[row for row in allrows if keyrow(row) not in ordinary]
 print('Following only additional rows',len(more))
 q=pair_end.run(more,True)
 assert q['mode']==68 and not q['survive'] and (q['cyclic'],q['Klein'],q['W mod 2'])==(58,6,4)
if __name__=='__main__':control()
