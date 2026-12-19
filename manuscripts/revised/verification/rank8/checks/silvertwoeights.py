"""One ordinary four and the first three possible supplementary indices."""
from fractions import Fraction as Q
from math import lcm,gcd,isqrt
from silverdata import C,T,B,M,f,primitive
from silvertwodirect import spectrum
from itertools import combinations_with_replacement as reps

def tuples():
    for a,b,c in reps(range(6,150,2),3):
        if a==b==6 or Q(3,4)-Q(1,a)-Q(1,b)-Q(1,c)>=Q(451,1000):continue
        L=(a,b,c)
        if a==6 and not (b%3==0 or c%3==0):continue
        yield L

def ordinary():
    for L in tuples():
        a,b,c=L
        if isqrt(a*b*c)**2!=a*b*c and isqrt(2*a*b*c)**2!=2*a*b*c:continue
        if any(x%p==0 and x%(p*p) and not any(i!=j and (x+y)%(p*p)==0 for j,y in enumerate(L))for i,x in enumerate(L)for p in (3,5,11,13,19,29,37,43)):continue
        yield L

def lists(last=4):
    for L in ordinary():
        A=1-Q(1,4)-sum(Q(1,x)for x in L)
        for m in range(2,last+1):
            for h in range(f.H[m],(200*C[m])//11+1,f.H[m]):
                s=A-Q(C[m],h)
                if not 0<s<Q(32,100) or Q(9998,10000)*s*s+Q(T[m]-2,B[m]*h*h)>=Q(124,1000):continue
                yield s,m,h,L

def scales(S):
    for n in range(6,121):
        P=primitive(n)
        for s,m,h,L in S:
            if m>=n or P//gcd(P,s.numerator)>=2000:continue
            U,y=divmod(C[n]*s.denominator,s.numerator)
            if y or U%8:continue
            for gap,q in [(2,1),(2,3),(2,5),(4,1),(4,3)]:
                e=n-gap
                k=U*q
                if e<5 or k<=100000 or k>=2000*C[e]:continue
                if k%lcm(h,*L) or (k//h)*B[e]%B[m] or pow(U,q.bit_length(),q):continue
                if any((q*M[n]*T[n]**z+(k//h)*M[m]*T[m]**z)%k for z in range(4)):continue
                yield n,e,q,k

def run():
    L=list(lists())
    print("Eight, one ordinary four. Triples and survivors",len(list(tuples())),list(ordinary()))
    print("  multiplier lists and maximum numerator",len(L),max(s.numerator for s,m,h,x in L))
    S=sorted(set(scales(L)))
    print("  prescribed scales",len(S))
    assert not any(list(spectrum(k,n,e,q)) for n,e,q,k in S)
if __name__=="__main__":run()