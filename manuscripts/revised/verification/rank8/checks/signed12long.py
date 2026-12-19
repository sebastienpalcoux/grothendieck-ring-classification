"""Both supplementary signed codegrees larger than two million, disc. 12."""
from fractions import Fraction as Q
from math import gcd,isqrt

from signed12direct import spectrum
from signed12four import f,C,T,B
from signedone import divs


def four():
    assert min(C[-2:])>516000000
    for n in range(10,len(T)):
        if C[n]>516000000:
            continue
        for e in range(6,n):
            if not 50<C[e]<=600000:
                continue
            for q in range(1,860*C[e]//C[n]+1):
                if q*B[e]%B[n]:
                    continue
                a=q*q*B[e]//B[n]
                if a*a+1>=a*T[n-e]:
                    break
                if C[e]//gcd(C[e],q*C[n])<=120:
                    yield n,e,q


def ordinary():
    for g,n4,n6,lim in ((6,1,1,Q(203,1000)),(8,2,0,Q(122,1000)),(8,1,1,Q(122,1000))):
        for w in (Q(0),Q(1,4),Q(1,6)):
            def extend(L,r,S):
                if not r:
                    energy=Q(9999,10000)*S*S+w*w/3
                    if 0<S<=lim and energy<(Q(411,10000) if g==6 else Q(224,10000)):
                        yield L,w,S
                    return
                for b in range(L[-1] if L else 4,401,2):
                    if (b==4 and L.count(4)>=n4) or (b==6 and L.count(6)>=n6):
                        continue
                    if S-Q(r,b)>lim:
                        break
                    if S*b>1:
                        yield from extend(L+(b,),r-1,S-Q(1,b))
            yield from extend((),4 if w else 6,1-w)


def primitive():
    t=[2,4]
    while len(t)<800:
        t.append(4*t[-1]-t[-2])
    for n in range(10,400):
        h=isqrt((t[n]+2)//(6 if n%2 else 1))
        for d in divs(2*n)[:-1]:
            while gcd(h,t[d]-2)>1:
                h//=gcd(h,t[d]-2)
        yield n,h


def scales(A):
    for n,h in primitive():
        for s in sorted(A):
            if h//gcd(h,s.numerator)>2000:
                continue
            assert n<=30
            D,r=divmod(C[n]*s.denominator,s.numerator)
            if r or D%f.Hn[n]:
                continue
            for e in range(6,n):
                if C[e]<=50:
                    continue
                for q in range(1,(2000*C[e]-1)//D+1):
                    k=D*q
                    if k<=100000 or k%f.Hn[e] or q*B[e]%B[n]:
                        continue
                    if pow(B[n]*D,k.bit_length(),k):
                        continue
                    a=q*q*B[e]//B[n]
                    if a*a+1>=a*T[n-e]:
                        break
                    # k restricted to the primitive prime support divides
                    # the sum of the ratios k/k_F at signed index e.
                    if gcd(k,pow(h,k.bit_length(),k))*C[e]>=k:
                        continue
                    yield n,s,e,q,k


def run():
    A=list(four())
    print("Twelve, two large pairs, four",len(A),max(C[e] for n,e,q in A))
    assert max(C[e] for n,e,q in A)<=194
    S=set(L[-1] for L in ordinary())
    print("  ordinary masses, largest numerator",len(S),max(s.numerator for s in S))
    assert max(s.numerator for s in S)<=433
    L=list(scales(S))
    print("  scales and indices",len(L),sorted(set(x[0] for x in L)))
    Z=[v for n,s,e,q,k in L for v in spectrum(k,n,e,q)
       if v[-1][0] in (6,8) and all(f.big(i,b,2000000) for i,b in v[0][1:])]
    print("  signed spectra",len(Z))
    assert not Z


if __name__=="__main__":
    run()
