"""Exact last numerical estimates and rational-row possibilities in cubic degree."""
from fractions import Fraction as Q
from math import isqrt

def main():
    for h, expected in ((24,{(1,2),(0,1)}),(72,{(1,4),(2,3),(1,2)})):
        actual = set()
        for a in range(isqrt(h)+1):
            for b in range(a,isqrt(h)+1):
                leftover = h-2-4*(a*a+b*b)
                if leftover < 2 or leftover % 2:
                    continue
                r = isqrt(leftover//2)
                if r % 2 and 2*r*r == leftover:
                    actual.add((a,b))
        assert actual == expected
        assert min(1-Q(2+2*(a+b),h) for a,b in actual) >= Q(2,3)
    t,s,q=Q(1,10**6),Q(11,24),Q(2,3)
    # sqrt(3t) is less than 7/4000.
    assert 3*t < Q(7,4000)**2
    lo=(s-3*t)/2+4*((q-3*t)/2-Q(3,2)*Q(7,4000))
    assert lo>Q(155,100)
    assert Q(21,9)<Q(153,100)**2
    print("Verified both rational rows and the strict cubic rotation exclusion.")
if __name__ == "__main__":
    main()
