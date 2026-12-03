from functools import cache
from collections import defaultdict
from math import gcd, isqrt, prod
from fractions import Fraction as F
from pathlib import Path
import sys
from paths import HERE
from sympy import factorint,divisors
from verify_cubic_600 import filter_rows,unit_gram,ceiling
def extract_power(n,p,k):
    while k and n%p==0:
        n//=p
        k-=1
    return k
@cache
def packet_parameters(A,C):
    q=1
    for p,e in factorint(A).items():
        q*=p**(e-(3*e-extract_power(C,p,3*e))//3)
    den=A//q
    cn=C//den**3
    return (q,den,cn)
@cache
def content_multiplier(n, den):
    return gcd(prod(p**(e//3) for p,e in factorint(n).items()),
               prod(p**(e//2) for p,e in factorint(n*den).items()))
@cache
def rat(short_content,rem):
    ds=[f for f in divisors(short_content) if f>=3]
    out=[]
    a,b=rem.numerator,rem.denominator
    for i,f in enumerate(ds):
        if not (b<a*f<=3*b):continue
        for g in ds[i:]:
            r=a*f*g-b*f-b*g
            if r<=0:continue
            h,m=divmod(b*f*g,r)
            if m==0 and h>=g and short_content%h==0:out.append((f,g,h))
    return out
def run(low,cap,units):
    masses=defaultdict(list)
    metadata={}; cand={}
    for line in open(units):
        x,y,delta=map(int,line.split())
        if y>cap+2:continue
        A=3+x+y
        for sign in (-1,1):
            C=(9+6*(x+y)+x*y+sign*delta)//2
            step,den,cn=packet_parameters(A,C)
            for k in range(den+1,3*cap//step+1):
                m=step*k;d=k*k*cn*den;n=k**3*cn
                pol=m,d,n
                if not ceiling(pol,cap):break
                content=gcd(m,k*content_multiplier(cn,den))
                s=F(den,k)
                masses[s].append(pol)
                meta=((x,y),sign);metadata[pol]=meta
                if not ceiling(pol,low):
                    rows=rat(content,1-s)
                    cand[pol]=(meta,rows)
    raw={}
    for pol,(meta,rr) in cand.items():
        s=F(pol[1],pol[2])
        cc=[v for v in masses[1-s] if (pol[2]%v[2]==0 or v[2]%pol[2]==0) and isqrt(pol[2]*v[2])**2==pol[2]*v[2]]
        if rr or cc:raw[pol]=meta,rr,cc
    print('rational and cubic packets before Gram tests:',len(raw),sum(bool(r[2]) for r in raw.values()),flush=True)
    results=[]
    for p,aux,c,h,r,o in filter_rows(raw,metadata):
        if o:results.append((p,aux,c,[],o))
        if r and unit_gram(p,aux,c,h)[2]:results.append((p,aux,c,r,[]))
    print('final',sorted(results),flush=True)
    return sorted(results)
if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
