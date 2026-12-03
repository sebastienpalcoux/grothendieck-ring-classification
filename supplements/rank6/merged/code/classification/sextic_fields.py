"""Bound quadratic/cubic conductor pairs by the trace norm and a negative norm."""
from math import gcd,isqrt,lcm
from fractions import Fraction as F
from sympy import factorint
def fundamental(a):
    if a%4==1:return all(e==1 for e in factorint(a).values())
    if a%4:return False
    k=a//4
    return k%4 in (2,3) and all(e==1 for e in factorint(k).values())
def cubic(b):
    return all((p==3 and e==2) or (p%3==1 and e==1) for p,e in factorint(b).items())
def invsqrt(n):
    scale=10**15
    return F(scale,isqrt(n*scale**2))
seen=[]
for a in range(5,578):
    if not fundamental(a):continue
    for b in range(7,121):
        if not cubic(b):continue
        d=gcd(a,2)
        c=lcm(a,b)
        m=(1-invsqrt(a//d)-2*invsqrt(b)-2*invsqrt(c//d))/6
        if m>0 and a*b*b*c*c*m**5*(1-5*m)>1:continue
        if any(p%4==3 for p in factorint(a)):continue
        seen.append((a,b))
expected={5:[7,9,13,19,31,37,43],8:[7,9,13,19,31,37,43],13:[7,9,13],17:[7,9,13],
**{a:[7,9] for a in (29,37,40,41)},65:[7,13],104:[7,13],**{a:[7] for a in (53,61,73,85,89,97,101,109,136)}}
assert sorted(seen)==sorted((a,b) for a,bs in expected.items() for b in bs)
print(len(seen),'possible conductor pairs for full degree.')
