"""Quintic field of conductor eleven, the three small norms.

An element is 11^r + 4 sum k_i b_i, b_i = z^(2^i) + z^(-2^i).
Evaluate its five conjugates at a primitive eleventh root modulo 23
for a short rejection test. Then multiply over the integers modulo
z^11 = 1, using 1 + z + ... + z^10 = 0 in the final extraction.
"""
from math import isqrt, prod

powers = [pow(2,i,11) for i in range(5)]
periods = [(pow(2,i,23) + pow(2,-i,23)) % 23 for i in powers]


def vectors(bound, prefix=()):
    if len(prefix)==4:
        last = -sum(prefix)
        if last*last <= bound:
            k = prefix+(last,)
            if all(k<=k[i:]+k[:i] for i in range(1,5)):
                yield k
        return
    m = isqrt(bound)
    for a in range(-m,m+1):
        if prefix and a<prefix[0]:
            continue
        if (sum(prefix)+a)**2 <= (4-len(prefix))*(bound-a*a):
            yield from vectors(bound-a*a,prefix+(a,))


def conjugate(k,i,t):
    b = [t]+[0]*10
    for j,a in enumerate(k):
        l = powers[(i+j)%5]
        b[l] = b[-l] = 4*a
    return b


def norm(k,t):
    old = [1]+[0]*10
    for i in range(5):
        b = conjugate(k,i,t)
        old = [sum(x*b[j-l] for l,x in enumerate(old)) for j in range(11)]
    assert len(set(old[1:])) == 1
    return old[0]-old[1]


def run():
    assert pow(2,11,23)==1
    assert norm((0,)*5,11)==11**5
    assert norm((1,0,0,0,0),0)==4**5*(-1)
    for r in (1,2):
        t = 11**r
        bound = 16*t*t//605
        ns = {11**(5*r-a) for a in (4,6,8) if (a+4)//5==r}
        residues = {n%23 for n in ns}
        count, test, keep = 0, 0, []
        for k in vectors(bound):
            count += 1
            if prod(t+4*sum(a*periods[(i+j)%5] for j,a in enumerate(k))
                    for i in range(5))%23 in residues:
                test += 1
                n = norm(k,t)
                if n in ns:
                    keep.append((k,n))
        print("Quintic",r,bound,count,test,keep)
        if r==1:
            assert keep==[((-1,0,0,1,0),11)]
        else:
            assert not keep


if __name__=="__main__":
    run()
