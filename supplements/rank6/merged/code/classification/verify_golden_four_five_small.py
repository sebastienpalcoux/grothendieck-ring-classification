"""Exact short-character obstruction for all golden (4,5) pairs with J<166."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def shell(c,unit,n):
 w=isqrt(n)
 for x in range(-w,w+1):
  t=2*c*unit+2*x
  if unit*unit+x*x+t*t>n:continue
  for y in range(-w,w+1):
   z=unit+c*x+y
   rem=n-unit*unit-x*x-y*y-z*z-t*t
   if rem<0:continue
   s=isqrt(rem)
   if s*s==rem:
    for k in {s,-s}:yield(unit,x,y,z,t,k)


def positive_obstruction(rows):
    columns=tuple(zip(*rows))
    for coeff in product((-1,0,1),repeat=4):
        v=[dot(coeff,column) for column in columns]
        if min(v)>=0 and max(v)>0:
            return True
    return False

def verify_moment_bound():
    t = Fraction(1, 166) + Fraction(1, 3500)
    target = Fraction(8815, 10000)
    offset = Fraction(14, 5) - 8*t
    difference = offset**2 - 96*t - 5*target**2
    assert offset > 0 and difference > 0
    assert difference**2 > 1920*target**2*t
    upper = Fraction(6, 5) - 2*(Fraction(11, 20) - 2*t)**2
    assert 0 < upper and 2*upper**2 < Fraction(881, 1000)**2


def run():
    verify_moment_bound()
    raw=Counter()
    for m,lower,upper in ((1,2,9),(3,4,17)):
        for b in range(lower,upper+1):
            for c in (-1,1):
                E=(1,c,1,-1,0,0)
                H=(1,c,-1,1,-c,0)
                for a,t in product(shell(c,1,b),shell(c,0,b*(m+1)//2)):
                    if dot(a,t)!=(0 if m==1 else b):
                        continue
                    raw[m,b]+=1
                    if (m,b)==(3,11):
                        assert all((sum(a)-e*a[-1],sum(t)-e*t[-1])!=(5,8) for e in (0,2))
                    else:
                        assert positive_obstruction((E,H,a,t))
    assert raw=={(1,2):4,(1,4):8,(3,4):4,(3,8):8,(3,11):40}
    print("Character frames:",sorted(raw.items()),"survivors: 0")

if __name__=='__main__':
    run()
