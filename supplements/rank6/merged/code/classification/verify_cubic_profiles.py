"""Exhaustive local and indicator screens for a cubic Perron field and one dual pair."""
from fractions import Fraction as Q
from math import isqrt
from sympy import factorint
from verify_sextic_harmonics import sqrt_upper, harmonic_bound

T = Q(1,10**6)
I = Q(1)
SLOPES = [(Q(i,8),Q(j,8)) for i in range(1,65) for j in range(1,33)]


def val2(x):
    return (x & -x).bit_length()-1


def profiles(c):
    for f in range(4,29 if c == 7 else 25):
        if f % 4 not in (0,3):
            continue
        for h in range(4,256):
            if f % 2 and h % 2:
                continue
            s = 1-Q(2,f)-Q(1,h)
            if (s-3*T)**2 > Q(4,c):
                continue
            a = val2(s.denominator)-val2(s.numerator)
            b,e = val2(f),val2(h)
            if a<max(b,e) or (a-b-e)%2:
                continue
            w=2**a*s
            if (w.numerator*pow(w.denominator,-1,4)-(f>>b)*(h>>e)-2)%4:
                continue
            ram = 7 if c == 7 else 3
            def inert(p):
                return p != ram and p%c not in (1,c-1)
            if any(v == 1 and f%p and (inert(p) or (p>3 and p!=ram))
                   for p,v in factorint(h).items()):
                continue
            if any(p>2 and v == 1 and h%p and inert(p)
                   for p,v in factorint(f).items()):
                continue
            yield f,h,s


def exclusions():
    result={}
    for c in (7,9):
        prime = c if c == 7 else 3
        constants = []
        for u,y in SLOPES:
            B,F=harmonic_bound(c,Q(-1,2),1/u,y/u,prime)
            if F>=0:
                constants.append((u,B,F))
        survivors=[]
        for f,h,s in profiles(c):
            if f == 4:
                # A=(1,1,a,b,r,r) has the Gaussian residue at two.
                # Both fixed-coordinate entries are even and r is odd.
                # Two distinct residues would force an isolated integral
                # block of mass 1/2 or 1/h since both require the cubic.
                if h % 2: raise AssertionError(h)
                possible=[]
                for r in range(-isqrt(h),isqrt(h)+1):
                    for a in range(-isqrt(h),isqrt(h)+1):
                        d=h-2-2*r*r-a*a
                        if d<0 or isqrt(d)**2!=d or r%2!=1 or a%2 or isqrt(d)%2:
                            continue
                        for b in (isqrt(d),-isqrt(d)):
                            J=2+a+b
                            if h%prime and 3*J*J>h*h: continue
                            possible.append(J)
                if not possible:continue
                q=1-Q(max(possible),h)
            else:
                # The only such candidates passing the elementary local tests.
                assert (c,f,h) in [(7,12,12),(7,28,4),(9,12,4)]
                if (c,f,h)!=(7,12,12):
                    survivors.append((f,h));continue
                maxsum=0
                # L,J even, and 3*(2L²+J²)<=144 by simultaneous Bessel.
                for L in range(-4,5,2):
                    for J in range(-6,7,2):
                        if 3*(2*L*L+J*J)<=144:
                            maxsum=max(maxsum,2*L+J)
                q=1-Q(maxsum,12)
            t=T
            lhs0=(s-3*t)/2
            vx=(q-3*t-3*sqrt_upper(3*t))/2
            if any(lhs0+u*vx>u*(B-F*lhs0**2) for u,B,F in constants):
                continue
            survivors.append((f,h))
        result[c]=survivors
    return result

if __name__ == "__main__":
    got=exclusions()
    expected={7:[(4,8),(28,4)],9:[(4,8),(4,24),(4,72),(12,4)]}
    assert got==expected,got
    print(got)
