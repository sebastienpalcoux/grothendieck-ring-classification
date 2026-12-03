"""Check the field count and primitive unit traces in the final quadratic bound."""
from math import isqrt


def fundamental(c):
    if c % 4 == 1:
        radicand = c
    elif c % 4 == 0 and (c//4) % 4 in (2, 3):
        radicand = c//4
    else:
        return False
    return all(radicand % (p*p) for p in range(2, isqrt(radicand)+1))


fields = [c for c in range(5, 226) if fundamental(c)]
assert len(fields) == 68 and max(fields) == 221
candidates = []
for c in range(226, 286):
    if not fundamental(c):
        continue
    upper_trace = 2*(c+225)//(c-225)
    for t in range(3, upper_trace+1):
        b = isqrt((t*t-4)//c)
        if t*t-4 == c*b*b:
            assert c*(t-2) == 225*(t+2)
            assert (225*(t+2))%2 == 1 and 225*(t+2) > 60**2
            candidates.append((c,t,b))
assert candidates == [(229,227,15),(237,77,5),(285,17,1)]
print("68 small fundamental discriminants;", candidates, "excluded by odd exponent.")
