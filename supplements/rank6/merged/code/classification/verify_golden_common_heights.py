"""Exact interval and parity tests above 10^8 for golden packets with common support."""
from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations_with_replacement,product
from math import gcd
from pathlib import Path
import sys
for root in (Path(__file__).resolve().parent,Path(__file__).resolve().parents[1]/'classification'):
    if (root/'verify_quadratic_lowmass.py').is_file():
        sys.path.insert(0,str(root));break
from verify_quadratic_lowmass import bezout
from verify_golden_common import rows,mul,conj

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def quadratic_pairs(bound):
    for L in range(5,4001,5):
        for y in range(1,L//2+1):
            if (L-y)%2 or 5*y*y>(4000-L)**2:continue
            N=(L*L-5*y*y)//4
            if N<=2*L or L*L%N:continue
            h=F(1,2)-F(L,N)
            if max(F(0),h-2/bound)**2+F(5*y*y,N*N)>F(1,5):continue
            yield L,y,N
def indicator_ok(H,v,parts,h,y,N,gaussian,bound,err):
    signatures=[];radical=[p[1] for p in parts]
    gap=1-max(F(0),h-2/bound)**2-F(5*y*y,N*N)
    assert gap>0
    for tail in product((-1,1),repeat=2 if gaussian else 4):
        signs=(1,1,0,0)+tail if gaussian else (1,1)+tail
        def permits(s,limit):
            # T=(U/sqrt(5),V), delta=(-h,-y*sqrt(5)/N)
            U=-h*dot(s,H);V=dot(s,radical)
            small=max(F(0),abs(U)-err)
            if small*small>5*limit**2*gap**2:return False
            square=small**2/5+V*V
            cross=max(F(0),abs(h*U+F(5*y,N)*V)-h*err-2*(abs(U)+err)/bound)
            cross_squared=cross**2/5
            return square+cross_squared/gap<=limit**2*gap
        e=(1,0,0,0,0,0)
        if (permits(e,F(1,4)) and permits(signs,F(1,4))
                and all(permits(tuple(a+b*z for a,z in zip(e,signs)),F(1,2)) for b in(-1,1))):
            signatures.append(signs)
    return signatures
def affine(H,v,chi,K,B,h,j,k0,gaussian,y,N,sigs):
    Q=dot(v,v); QB=dot(B,B);A=(1,-1,0,0,0,0);T=(0,0,1,-1,0,0)
    def base(i,k,l):
        ans=F(A[i]*A[k]*A[l]+(1-2*gaussian)*(A[i]*T[k]*T[l]+A[k]*T[i]*T[l]+A[l]*T[i]*T[k]),2)
        for mass,anchor,direction,n,trace in ((h,H,v,Q,0),(j,K,B,QB,1-2*k0)):
            ans+=mass*anchor[i]*anchor[k]*anchor[l]
            ans+=(anchor[i]*direction[k]*direction[l]+anchor[k]*direction[i]*direction[l]
                   +anchor[l]*direction[i]*direction[k]+trace*direction[i]*direction[k]*direction[l])/n
        return ans
    z=bezout(v)
    r=-sum(z[i]*z[k]*z[l]*base(i,k,l) for i,k,l in product(range(6),repeat=3) if z[i]*z[k]*z[l])%1
    for i,k,l in combinations_with_replacement(range(6),3):
        step=v[i]*v[k]*v[l];val=base(i,k,l)+r*step
        if val.denominator!=1 or (not step and val<0):return False
    a,b=(h*Q).as_integer_ratio()
    shift=[F(5*y,N)*Bi for Bi in B]
    if any(not vi and z+(i==0)<0 for i,(vi,z) in enumerate(zip(v,shift))):return False
    surviving=set()
    for k in range(2*b):
        if any((a*(r+k)*vi/b+z).denominator!=1 for vi,z in zip(v,shift)):continue
        def dual(i):return 5-i if gaussian and i in (2,3) else i
        def C(i,l,m):return base(i,l,m)+(r+k)*v[i]*v[l]*v[m]
        odd={m for m in range(6) if any(C(i,dual(i),m)%2 for i in range(6))}
        possible=[sig for sig in sigs if all(sig[m]!=-1 for m in odd)]
        surviving.update(possible)
    return surviving
def check():
    counts=Counter();survivors=Counter(); root=10000;bound=F(root**2);err=F(6,root)
    for L,y,N in quadratic_pairs(bound):
        counts['pairs']+=1
        J=((L-y)//2,y);Ji=tuple(F(b,N) for b in conj(J));j=F(L,N);h=F(1,2)-j
        t=mul((0,1),Ji);k0=(2*t[0]+t[1])/j
        for chi in rows(J):
            A,B=zip(*chi);AA=(2*A[2],A[4],A[5]);BB=(2*B[2],B[4],B[5])
            v3=[AA[(i+1)%3]*BB[(i+2)%3]-AA[(i+2)%3]*BB[(i+1)%3] for i in range(3)]
            g=reduce(gcd,v3)
            if not g:continue
            if max(v3)<=0:v3=[-z for z in v3]
            if min(v3)<0:continue
            v=(0,0,v3[0]//g,v3[0]//g,v3[1]//g,v3[2]//g)
            parts=[mul(x,Ji) for x in chi];K=[a+k0*b for a,b in chi]
            H=[(F(i<2,2)-j*K[i])/h for i in range(6)]
            if any(not v[i] and (H[i]<1 or H[i].denominator!=1) for i in range(6)):continue
            inv=[i for i in range(6) if not v[i] and H[i]==1]
            if len(inv)>2 or any(B[i] or abs(A[i])!=1 for i in inv):continue
            counts['frames']+=1
            for gauss in (False,True):
                sigs=indicator_ok(H,v,parts,h,y,N,gauss,bound,err)
                if not sigs:continue
                counts['signed frames']+=1
                allowed=affine(H,v,chi,K,B,h,j,k0,gauss,y,N,sigs)
                if not allowed:continue
                survivors[L,y,N]+=1
                assert not gauss and h==F(3,10) and sum(H)==F(4,3)
                assert allowed=={(1,1,1,1,1,1)}
    assert counts=={'pairs':162,'frames':1206,'signed frames':100}
    assert survivors=={(45,15,225):2}
    print(dict(counts),dict(survivors))
if __name__=='__main__':check()
