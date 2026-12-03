"""Ordinary C5+40 rotation spectra by an integer Ramanujan/Gauss formula.

This verifies a finite range, independently of any associator. A successful
run is not a categorification certificate. The all-power argument is in the
accompanying mathematical note.
"""
from functools import cache
from math import gcd
from pathlib import Path
import argparse
import json


@cache
def factors(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            a=0
            while n%p==0:n//=p;a+=1
            out.append((p,a))
        p+=1
    if n>1:out.append((n,1))
    return tuple(out)


@cache
def phi(n):
    out=n
    for p,a in factors(n):out=out//p*(p-1)
    return out


def mu(n):
    f=factors(n)
    return 0 if any(a>1 for p,a in f) else (-1)**len(f)


def ramanujan(m,j):
    q=m//gcd(m,j)
    return mu(q)*phi(m)//phi(q)


def chi5(a):
    return (0,1,-1,-1,1)[a%5]


def divisors(n):
    out=[1]
    for p,a in factors(n):
        out=[d*p**b for d in out for b in range(a+1)]
    return sorted(out)


def sequences(limit):
    B=[0,1];L=[2,40]
    for n in range(2,limit+1):
        B.append(40*B[-1]+5*B[-2])
        L.append(40*L[-1]+5*L[-2])
    for n in range(1,limit+1):assert L[n]==10*B[n-1]+40*B[n]
    return B,L


def numerator(n,j,B,L):
    total=0
    for m in divisors(n):
        h=n//m
        u=(1+9*(-1)**m+8*int(m%3==0))//2
        if m%5:
            total+=(L[h]//10+B[h]*u*chi5(m))*ramanujan(m,j)
        else:
            t=m;p5=1
            while t%5==0:t//=5;p5*=5
            # sqrt(5) times the primitive quadratic character sum modulo m.
            gauss=0
            if j%(p5//5)==0 and j%p5!=0:
                gauss=p5*chi5(t)*chi5(j//(p5//5))*ramanujan(t,j)
            total+=(L[h]//2)*ramanujan(m,j)+B[h]*u*gauss
    return total


def spectrum(n,B,L):
    out=[]
    for j in range(n):
        z=numerator(n,j,B,L)
        assert z%n==0,('nonintegral multiplicity',n,j,z)
        a=z//n
        assert a>=0,('negative multiplicity',n,j,a)
        if n%2:assert a%4==0,('odd-power four-divisibility',n,j,a)
        out.append(a)
    assert sum(out)==B[n-1]
    return out


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--max-power',type=int,default=125)
    ap.add_argument('--certificate',type=Path)
    args=ap.parse_args()
    assert args.max_power>=5
    B,L=sequences(args.max_power)
    small={}
    for n in range(1,args.max_power+1):
        s=spectrum(n,B,L)
        if n<=5:small[str(n)]=s
    result={'max_power':args.max_power,'multiplicities_checked':args.max_power*(args.max_power+1)//2,
            'small_spectra':small,'result':'all nonnegative integers; all odd-power multiplicities divisible by four',
            'scope':'Necessary rotation consistency, not categorical existence.'}
    print(json.dumps(result,indent=2))
    if args.certificate:args.certificate.write_text(json.dumps(result,indent=2)+'\n')
