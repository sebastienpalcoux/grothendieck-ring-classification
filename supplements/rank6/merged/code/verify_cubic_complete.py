"""Exact rational bounds for the all-height cubic-sector argument."""
from fractions import Fraction as F

def f(s):
    return F(str(s))

# Sign-isolate the ordered roots of y^3-y^2-2y+1.
roots = [('1.801937735','1.801937736'), ('.445041867','.445041868'),
         ('-1.246979604','-1.246979603')]
w = [(f('.1075743'), f('.1075744')), (f('.5431339'), f('.5431340')),
     (f('.3492916'), f('.3492917'))]
def polynomial(x):
    return x**3-x*x-2*x+1
for (left,right),(wlo,whi) in zip(roots,w):
    low,high = f(left),f(right)
    assert polynomial(low)*polynomial(high)<0
    # D_A(y)=1+y+2y^2 using the cubic relation.
    d_lo = 1+low+2*min(low**2,high**2)
    d_hi = 1+high+2*max(low**2,high**2)
    assert wlo<1/d_hi<=1/d_lo<whi

(w0,W0),(w1,W1),(w2,W2) = w
# H_Delta=(1+2/sqrt(7))/(3*sqrt(Delta)).
assert f('2.6457')**2 < 7
for delta,H,cut1,cut2 in [(5,f('.262'),F(6,5),F(5,2)),
                            (13,f('.163'),F(11,10),F(11,10))]:
    assert (1+2/f('2.6457'))**2 < 9*delta*H**2
    for weight,bound in [(w1,cut1),(w2,cut2)]:
        assert 4*H**2 < bound**2*(weight**2-H**2)
assert f(roots[1][0])-f(roots[2][1])>f('1.69')
assert (F(6,5)+F(5,2))/f('1.69')<f('2.2')
M=400000
assert w0*w0*300**2/(300**2+4)>f('.10757')**2
assert w2-2*W0-F(12,M)>f('.1340')
assert w2-2*W0-F(12,300)>f('.0940')
assert (f('.0940')+f('.10757'))**2 > F(4,21*5)
assert f('.10757')**2 + f('.1340')**2 > f('.0294')
for k in (5,17,29):
    assert pow(3,(k-1)//2,k)==k-1
assert 3%8 in (3,5) and pow(3,6,13)==1
V=w0*w2
Vp=w1*w2
vP=W1*W2
T=F(100,101)
assert min(w0*w1,w1*w2)>f('.058')
assert f('.058')*T+f('.0294')>F(1,13)
assert 2*V*T+f('.0294')>F(1,13)
assert F(1,13)-f('.0294')-V*T<f('.011')
# If an exceptional coordinate exists then s<.25 and b>V.
assert f('.011')<Vp/16 and Vp*F(3,8)>W0*W2
assert f('.278')**2>F(1,13)
assert w2*(w2-f('.278'))/2-W0**2>f('.0008')
assert 42+20*vP/V<150
upper=(W2**2+W0**2*W1/w2)*(F(1,13)-f('.10757')**2-V*T)
assert upper<f('.06279')**2
assert w2*w2-W0*W1>f('.06357')
assert M*(f('.06357')-f('.06279'))/2>150
print("Verified the embedding intervals, four conductor exclusions, and the relative-center third-indicator inequality.")

from collections import Counter
from math import gcd, isqrt
from itertools import product

SCALE=10**9
def residue_classes_13():
    roots=[y for y in range(13) if (y**3-y*y-2*y+1)%13==0]
    assert roots==[3,5,6]
    return {(a,b,c) for a,b,c in product(range(13),repeat=3)
            if all(((a+b*y+c*(y*y-1))**2+4)%13==0 for y in roots)}

def stable_norm(a,b,c,k):
    A=a*a+b*b+c*c+4
    B=2*a*b+2*b*c+c*c
    C=2*a*c+b*b+2*b*c+c*c
    m=gcd(A,gcd(B,C))
    if m%k or isqrt(m//k)**2!=m//k:
        return False
    a,b,c=A//m,B//m,C//m
    e,f,g=a+c,b+c,a+b+c
    return a*(e*g-f*f)-b*(b*g-c*f)+c*(b*f-c*e)==1

def verify():
    residues=residue_classes_13()
    assert len(residues)==8
    survived=[]
    counts=Counter()
    for k,limit in ((2,300),(5,300),(13,400000),(17,300),(29,300)):
        # P_0>2c, and the two nonprincipal conjugates determine strips.
        for c in range(limit//2+1):
            b0=801937736*c//SCALE
            for b in range(max(0,b0-3),b0+4):
                a0=(801937736*c-445041868*b)//SCALE
                for a in range(max(0,a0-3),a0+4):
                    if not b+c or a+b+2*c>limit:
                        continue
                    if k==13 and (a%13,b%13,c%13) not in residues:
                        continue
                    # Outward-rounded tests for each small conjugate.
                    p1=SCALE*a+445041868*b-801937736*c
                    p2=SCALE*a-1246979604*b+554958132*c
                    error=b+c
                    bound1=11*SCALE//10 if k>=13 else 6*SCALE//5
                    bound2=11*SCALE//10 if k>=13 else 5*SCALE//2
                    if abs(p1)>=bound1+error or abs(p2)>=bound2+error:
                        continue
                    counts[k]+=1
                    if stable_norm(a,b,c,k):
                        survived.append((a,b,c,k))
    print('Nonconstant triples tested for stable norm', sorted(counts.items()))
    assert counts=={2:656,5:656,13:1284,17:263,29:263}
    assert not survived, survived
    return counts
if __name__=='__main__':
    verify()
