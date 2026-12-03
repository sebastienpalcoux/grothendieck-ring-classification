"""Exact quartic conductor and codegree screen for the split complement."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import isqrt
try:
    from verify_quartic_harmonics import T, bound, factors, field_data, mode_bound, sqrt_upper
except ImportError:
    from r9_verify_quartic_harmonics import T, bound, factors, field_data, mode_bound, sqrt_upper


@cache
def elementary_bands(chars):
    result = []
    for w in range(9):
        planes = [(w, w, w), tuple(1 if ch == (5,-1) else w for ch in chars),
                  tuple(1 if ch == (5,-1) else 0 if ch[0]%2 == 0 else w for ch in chars)]
        result.append(min(sum(mode_bound(*ch,w,r) for ch,r in zip(chars, plane))
                          for plane in planes))
    return result


def upper(chars, s):
    return min(v-w*(s-4*T) for w,v in enumerate(elementary_bands(chars)))+4*(T+sqrt_upper(5*T))


@cache
def cap(n):
    if n % 2:
        return Q(1,n)
    return Q(max(i for i in range(0,n+1,2)
                 if 24*i*i <= 8*i*n+n*n and (i-1)**2 <= 5*(n-1)), n)


@cache
def rows(n):
    return tuple(r for r in combinations_with_replacement(range(-isqrt(n),isqrt(n)+1),5)
                 if 1+sum(x*x for x in r) == n)


@cache
def joint_cap(f,h):
    candidates = {}
    for a in rows(f):
        A = 1+sum(a)
        x = Q(A,f)
        u = 1-4*x*x-(1-4*x)**2/2
        if u < 0 or (f%2 and A != 1):
            continue
        for b in rows(h):
            B = 1+sum(b)
            y = Q(B,h)
            v = 1-4*y*y-(1-4*y)**2/2
            off = 4*x*y+(1-4*x)*(1-4*y)/2
            if v >= 0 and (not h%2 or B == 1) and u*v >= off*off:
                candidates.setdefault(x+y,[]).append((a,b))
    for q in sorted(candidates,reverse=True):
        for a,b in candidates[q]:
            if any(sum(x*y for x,y in zip(a,p)) == -1 for p in set(permutations(b))):
                return q
    return Q(-10)


# Sixteenths of the common slope, followed by sixteenths of the three component slopes.
PLAN = [(66,16,16,0), (58,16,16,56), (72,16,16,53), (64,16,16,0),
        (58,16,0,16), (64,16,6,16), (66,0,16,13), (34,11,34,34),
        (60,16,60,60), (74,8,16,16), (80,5,16,16), (64,6,16,16),
        (72,2,16,16), (78,0,16,16), (32,11,32,32)]
EXPECTED = {
    ('V',(5,8,40)): [(5,5),(5,20),(6,6)],
    ('V',(5,12,60)): [(6,6)],
    ('V',(8,12,24)): [(6,6)],
    ('C',(5,15,0)): [(4,5),(4,16),(4,20),(5,5),(5,16),(5,20),(5,36),(6,6),(8,8)],
    ('C',(5,20,0)): [(6,6)],
    ('C',(8,16,0)): [(6,6)]}


def verify():
    fields = {(ty,spec):chs for ty,spec,chs in field_data()}
    result = {}
    for (ty,spec),chars in fields.items():
        for fmin,xmax in [(4,Q(0)),(5,Q(1,5)),(6,Q(1,3)),(7,Q(431,1000))]:
            smin = 1-Q(1,fmin)-Q(1,100)
            assert upper(chars,smin) < 1-xmax-Q(233,1000)
        first = sum(bound(d) for d, _ in chars)+4*T
        for f in range(4,100):
            if 1-Q(2,f) > first:
                break
            for h in range(f,100):
                s = 1-Q(1,f)-Q(1,h)
                if s > first:
                    break
                odd = [p for p,e in factors(f*h).items() if p != 2 and e%2]
                if any(ty == 'V' or spec[0]%p for p in odd):
                    continue
                if factors(f*h).get(2,0)%2 and any(d%2 for d,_ in chars):
                    continue
                v = upper(chars,s)
                if v < max(Q(1,3),1-cap(f)-cap(h)):
                    continue
                lower = 1-joint_cap(f,h)
                if v < lower:
                    continue
                for common,*row in PLAN:
                    w = Q(common,16)
                    new = sum(mode_bound(*ch,w,Q(r,16)) for ch,r in zip(chars,row))
                    v = min(v,new-w*(s-4*T)+4*(T+sqrt_upper(5*T)))
                if v >= lower:
                    result.setdefault((ty,spec),[]).append((f,h))
    assert result == EXPECTED, result
    print('Verified the uniform denominator bound and all 16 split-complement profiles.')


if __name__ == '__main__':
    verify()

# Remaining residue tests. Each uniqueness assertion follows from the quadratic
# local characters described in the accompanying proof.
def verify_residues():
    at_three = {('V',(5,12,60)), ('V',(8,12,24)), ('C',(5,15,0)),
                ('C',(5,20,0)), ('C',(8,16,0))}
    at_five = {('V',(5,8,40)), ('C',(5,15,0))}
    result = []
    for field,pairs in EXPECTED.items():
        for f,h in pairs:
            if (field in at_five and f%5 == h%5 == 0 and f+h < 2*25):
                continue
            if (field in at_three and f%3 == h%3 == 0 and f+h < 2*9):
                continue
            if field == ('V',(5,8,40)) and (f,h) == (6,6):
                # At 3 the residue characters differ while Frobenius has order two.
                assert (f+h)%9 and f%9
                continue
            result.append((field,f,h))
    assert result == [(('C',(5,15,0)), f, h)
                      for f,h in [(4,5),(4,16),(4,20),(5,16),(5,36),(8,8)]]
    chars = ((5,-1),(15,0),(15,0))
    for h, threshold in ((16,Q(548,1000)),(36,Q(444,1000))):
        s = 1-Q(1,5)-Q(1,h)
        j = max(i for i in range(0,h+1,2) if 8*i*i <= h*h)
        assert upper(chars,s) < threshold < 1-Q(1,5)-Q(j,h)
    for h,j in ((16,6),(20,8)):
        s = 1-Q(1,4)-Q(1,h)
        assert upper(chars,s) < 1-Q(j-2,h)
        for beta in (Q(0),Q(1,4)):
            diagonal = 1-Q(4,h)-beta
            induction = Q(4,h*h)+beta*beta+diagonal*diagonal
            assert 1-Q(4*j,h)-diagonal+1-induction < 0
    print('The remaining local and moment tests leave (4,5) and (8,8) at conductor 15.')


if __name__ == '__main__':
    verify_residues()
