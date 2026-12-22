"""Bound on a rational signed complementary codegree at a small pair."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

def sums(f,m):
    # Sum of the indicator evaluations on m characters of one codegree.
    if f%2:
        return [m]
    return [k for k in range(-m*f,m*f+1,2)
            if 16*k*k+(m*f-4*k)**2<=4*m*f*f]

def candidates():
    h=F(1,2000)
    e=F(64,1000)
    for i in range(4,8):
        for j in range(i,17):
            for k in range(j,100):
                lengths=(i,j,k)
                t=1-sum(F(1,f) for f in lengths)
                if not F(3,10)<t<F(57,100)+h:
                    continue
                S=t*t+4*sum(F(1,f*f) for f in lengths)
                lo=max(2*t-1-2*h,1-2*t,4*t+1/t-4-4*h,6*t*t-7*t+2-7*h,
                       2*S-1-3*h)
                hi=F(708,1000)-t+h
                if t<F(448,1000)+h:
                    hi=max(hi,min(F(448,1000),F(895,1000)-t+h))
                if lo>hi:
                    continue
                groups=tuple(Counter(lengths).items())
                for values in product(*(sums(f,m) for f,m in groups)):
                    Q=1-sum(F(z,f) for z,(f,m) in zip(values,groups))
                    if Q+e<lo or Q-e>hi:
                        continue
                    if sum(F((z+2*m)**2,m*f*f) for z,(f,m)
                           in zip(values,groups))>1:
                        continue
                    yield lengths,values

def run():
    rows=list(candidates())
    print("Signed fourth length at least 2000", len(rows))
    assert not rows


if __name__=='__main__':
    run()
