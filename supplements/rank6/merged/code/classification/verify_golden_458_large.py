"""Check the six signs and outward rational estimates in the (4,5,8,N) obstruction."""
from fractions import Fraction as Q
from itertools import product


def exceptional_evaluations():
    pairs = set()
    for a, b, c, x, y, indicator in product((-1, 1), repeat=6):
        four = (1, a, b, c, 0, 0)
        five = (1, a, -b, -c, x, 0)
        eight = (1, -a, b, -c, 0, 2*y)
        if sum(five) != 1 or any(min(row) >= 0 for row in (four, five, eight)):
            continue
        L = sum(four)
        P = sum(eight[:5]) + indicator*eight[5]
        if 2*(Q(L,4)**2 + Q(P,8)**2) > 1:
            continue
        if 1-Q(L,4)-Q(1,5)-Q(P,8) < Q(3,10):
            pairs.add((L,P))
    return pairs


assert exceptional_evaluations() == {(2,4)}
N = 3500
s = Q(17,40)-Q(1,N)
D = Q(42,100)*N*N
assert s-Q(1,N) > Q(42,100)
assert Q(6,N) < Q(42,1000)**2
margin = (1-2/(s*D))*(Q(3,10)-Q(42,1000))-Q(255,1000)
assert margin > 0 and margin**2 > 24/D
assert s-2/D > Q(423,1000)
assert 5*(1-2*Q(423,1000)**2)**2 < Q(144,100)**2
print('All 64 sign choices and the uniform bounds above N = 3500 verified.')
