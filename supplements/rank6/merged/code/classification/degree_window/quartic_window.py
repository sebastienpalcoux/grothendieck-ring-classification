from quartic_scale import *
import verify_quartic_600 as Q
from itertools import combinations_with_replacement
from collections import Counter
from time import time
def moments(alpha,roots,group):
    rows=[Q.recip(x) for x in roots]
    el=[[Q.sub(Q.times(roots[i],rows[h[i]]),Q.val(1)) for i in range(4)] for h in group]
    results=[]
    for depth in (2,3):
        for word in combinations_with_replacement(range(3),depth):
            lo=hi=0
            for i in range(4):
                x=rows[i]
                for k in word:x=Q.times(x,el[k][i])
                lo+=x[0];hi+=x[1]
            C=alpha[-1];z=-(-lo*C//Q.T)
            assert z==hi*C//Q.T,(alpha,word,lo,hi)
            results.append((word,F(z,C)))
    return results
def integral_moments(moms,s,extra,flip):
    for word,m in moms:
        q=m*s
        if extra and all(flip[i] for i in word):q+=Q.complement(*extra,len(word))
        if q<0 or q.denominator!=1:return False
    return True
@cache
def rad(n):return prod(factorint(n))
def run_file(src,low,high):
    Q.T=1<<136
    t=time();surv=[];cnt=Counter()
    for line in open(src):
        A,B,C=alpha=tuple(map(int,line.split()))
        if 2*A<=low or A>high+117:continue
        step=flags(A,B,C);den=A//step
        rmax=min(2*den,(high+117)//step);rmin=max(den+1,low//step+1)
        if rmin>rmax:continue
        n0=C//den**4;base=(step,B//den**2,C//den**3,n0)
        if not Poly(X**4-A*X**3+B*X**2-C*X+C,X).is_irreducible:continue
        roots=Q.roots_cache(alpha)
        if any(x[0]>39*Q.T for x in roots[:-1]):continue
        pr=Q.partitions(alpha)
        if len(set(pr.values()))==3:gi=0
        elif len(pr)==1:gi=next(i for i,g in enumerate(Q.groups) if i and g[1] in pr)
        else:continue
        g=Q.groups[gi];discs=[pr.get(h) for h in g]; chars=(1,) if gi else (0,1,2)
        disc=discs[1] if gi else prod(discs)
        if gi and any(p%4==3 for p in factorint(disc)):continue
        pprime=list(map(Q.recip,roots))
        wt={k:F(Q.fourier(pprime,g,k,gi)[0],Q.T)*discs[k] for k in chars}
        if gi:
            y=Q.sub(pprime[0],pprime[g[1][0]]);z=Q.sub(pprime[g[0][0]],pprime[g[2][0]])
            wtq=F(Q.times(y,y)[0]+Q.times(z,z)[0],Q.T)
            required=disc
            for p,e in factorint(n0).items():
                if e%4 and required%p:required*=p
            wt[3]=wtq*max(15,required)
        w=max(wt.values())
        if w*den**2>rmax**2:continue
        moms=moments(alpha,roots,g)
        cnt['alpha']+=1
        c0=gcd(step,gcd(rootpart(base[1],2),gcd(rootpart(base[2],3),rootpart(n0,4))))
        h0=rootpart(n0,2)
        for k in range(rmin,rmax+1):
            if w*den**2>k*k:continue
            P=tuple(z*k**(j+1) for j,z in enumerate(base))
            if not contains(P,high):break
            if contains(P,low) or P[-1]%2 or (not gi and P[-1]%disc):continue
            cnt['scaled']+=1
            s=F(den,k);rn=k-den;gg=gcd(rn,k);u,v=rn//gg,k//gg
            if not integral_moments(moms,s,None,None):rr=[]
            else:
                rr=[]
                for a in divisors(c0*k):
                    if a<3:continue
                    dp=u*a-v
                    if not dp>0 or a*u>2*v:continue
                    b,rem=divmod(a*v,dp)
                    if rem or b>high or (c0*k)%b:continue
                    if a!=b:ok=Q.allowed_ratio(P[-1]*a*b,disc)
                    else:ok=any(Q.allowed_ratio(P[-1]*a*b,disc*d) for d in divisors(2*a))
                    if ok:rr.append((a,b))
            if rr:surv.append((alpha,P,rr,None,gi,tuple(False for _ in g),disc));print('**',surv[-1],flush=True)
            for j in divisors(gg*gg*h0):
                M=u*v*j;N=v*v*j
                if M>2*high or high*high-M*high+N<0:continue
                dd=j*(u*u*j-4)
                if dd<=0 or square(dd):continue
                delta=Q.fundamental(dd)
                if delta not in pr.values() or not Q.allowed_ratio(P[-1]*N,disc*delta):continue
                hindex=discs.index(delta);flip=tuple(i!=hindex for i in range(3))
                if wt[hindex]*s*s+2*delta*F(M*M-4*N,N*N)>1:continue
                if not integral_moments(moms,s,(M,N),flip):continue
                surv.append((alpha,P,None,(M,N),gi,flip,disc));print('**',surv[-1],flush=True)
    print('final',cnt,len(surv),'time',time()-t,flush=True);return surv
if __name__=='__main__':run_file(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
