"""Exact one-irrational-pair frame sieve over discriminants 85 through 97."""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt,lcm
from verify_quadratic_tenth import fundamental,survivors,triple_frames

FIELDS = tuple(c for c in range(78,101) if fundamental(c))


def profiles(prefix=(), left=4, mass=Q(0)):
    if not left:
        if Q(8,9)<=mass<=Q(14,15):
            yield prefix
        return
    # The three exceptional prefixes are omitted by the stated short-row tests.
    assert mass < Q(8,9)
    for f in range(prefix[-1] if prefix else 3, int(left/(Q(8,9)-mass))+1):
        new=prefix+(f,)
        if new not in ((3,3,3),(3,3,4),(3,3,6)):
            yield from profiles(new,left-1,mass+Q(1,f))


def pell_possible(s,Q0,c):
    A, B = 1/s**2, 4/(s*Q0)
    d = lcm(A.denominator,B.denominator)
    a,b=int(d*A),int(d*B)
    if c>A:
        for k in range(1,isqrt(int(B/(c-A)))+1):
            z=a*k*k+b
            if isqrt(z//(d*c))**2*d*c==z:
                return True
        return False
    for modulus in (*range(2,130),256,243,625):
        squares={d*c*i*i%modulus for i in range(modulus)}
        if all((a*j*j+b)%modulus not in squares for j in range(modulus)):
            return False
    return True


def run():
    assert FIELDS==(85,88,89,92,93,97)
    for c in FIELDS:
        # c(t-2)>=81(t+2) suffices for s<=1/9. Handle smaller t exactly.
        for t in range(3,1+int(Q(2*(c+81),c-81))):
            if c*(t-2)<81*(t+2):
                assert isqrt((t*t-4)//c)**2*c!=t*t-4
    # Bounds used in the two nonrational-trace tests.
    for c in (85,89,97):
        assert all(c*isqrt((t*t-4)//c)**2!=t*t-4 for t in range(3,83))
    results=set()
    for p in profiles():
        if p[:2]==(3,3) and all(f%3 for f in p[2:]):
            continue
        if p==(3,4,5,7):
            continue
        if max(Counter(p).values())>=3:
            assert p in ((3,5,5,5),(4,4,4,6),(4,4,4,7))
        if p==(4,4,4,7):
            assert not triple_frames(4,7)
            continue
        s=1-sum(Q(1,f) for f in p)
        for Q0,_ in survivors(p):
            for c in FIELDS:
                if pell_possible(s,Q0,c):
                    results.add((c,p,Q0))
    assert results=={(85,(3,4,4,12),3),(97,(3,4,4,12),3),
                      (89,(4,4,5,5),10)}
    print('Three necessary profiles across the six discriminants 85 through 97.')


if __name__=='__main__':
    run()
