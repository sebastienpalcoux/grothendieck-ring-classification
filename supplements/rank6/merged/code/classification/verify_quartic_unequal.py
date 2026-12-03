"""Eigenvalue and signed-row screens for unequal quadratic complementary codegrees."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, product
from math import isqrt
try:
    from verify_quartic_harmonics import T, field_data, sqrt_upper
except ImportError:
    from r9_verify_quartic_harmonics import T, field_data, sqrt_upper

SLOPES = tuple(Q(i,2) for i in range(17))


@cache
def mode_values(h, chi, delta_squared):
    x2 = Q(1,h)-2*delta_squared
    if x2 < 0:
        return None
    limit = sqrt_upper(x2)
    result = [None]*len(SLOPES)
    for r in SLOPES:
        if h%2:
            peak = sqrt_upper((1+r*r+2*abs(r*chi))/h)
            at_one = sqrt_upper((1+r*r+2*r*chi)/h)
        else:
            peak = sqrt_upper(max(r*r,4)/Q(h))
            at_one = sqrt_upper(r*r/h)
        loss = h*(peak-at_one)
        base = peak-2*loss*delta_squared
        for i,w in enumerate(SLOPES):
            a = abs(w-r)
            t = min(limit,a/(2*loss)) if loss else limit
            value = base+a*t-loss*t*t
            if result[i] is None or value < result[i]:
                result[i] = value
    return result


@cache
def other_totals(others):
    return [a+b for a,b in zip(*(mode_values(*ch,Q(0)) for ch in others))]


def upper(others, chosen, s, delta_squared):
    mode = mode_values(*chosen,delta_squared)
    if mode is None:
        return Q(-100)
    return min(a+b-w*(s-4*T) for a,b,w in zip(other_totals(others), mode, SLOPES))+4*(T+sqrt_upper(5*T))


@cache
def floor_ceilings(J,d,t):
    # Orient the plus embedding toward the larger codegree.
    N = (J*J-d*t*t)//4
    A = isqrt(J-4)
    B = isqrt(J//d)
    bs = [b for b in product(range(-B,B+1),repeat=5) if sum(i*i for i in b)==J//d]
    caps = set()
    for a in combinations_with_replacement(range(-A,A+1),5):
        if sum(i*i for i in a)!= J-4:
            continue
        for b in bs:
            if sum(i*j for i,j in zip(a,b))!=t or any((i*i-d*j*j)%4 for i,j in zip(a,b)):
                continue
            aa,bb = 2+sum(a),sum(b)
            q = 1-Q(aa*J-bb*d*t,2*N)
            diff2 = Q(d*(J*bb-aa*t)**2,4*N*N)
            if q>=Q(1,3) and 2*diff2<=1:
                caps.add(q)
    return min(caps, default=Q(2))


def verify():
    fields = {(ty,spec):chars for ty,spec,chars in field_data()}
    finite = []
    tail_refined = 0
    for (ty,spec),chars in fields.items():
        for j in (range(1) if ty=='C' else range(3)):
            chosen = chars[j]
            d = chosen[0]
            others = tuple(c for i,c in enumerate(chars) if i!=j)
            # If h>=30, v<=1/30 and u-v<=1/sqrt(2d).
            width = sqrt_upper(Q(1,2*d))
            smin = 1-width-Q(2,30)
            if upper(others,chosen,smin,Q(0)) >= Q(1,3):
                tail_refined += 1
                for k in range(1+int(100*width)):
                    lo,hi = Q(k,100),Q(k+1,100)
                    assert upper(others,chosen,1-hi-Q(2,30),lo*lo)<Q(1,3), (ty,spec,d,k)
            # The larger root h<30 implies trace J<60.
            for J in range(2*d,60,d):
                for t in range(1,J):
                    fourN = J*J-d*t*t
                    if fourN<=0 or fourN%4 or d*t*t>=(60-J)**2:
                        continue
                    N = fourN//4
                    if J*J%N or Q(J,N)>Q(1,2):
                        continue
                    ub = upper(others,chosen,1-Q(J,N),Q(d*t*t,N*N))
                    if ub<Q(1,3):
                        continue
                    floor = floor_ceilings(J,d,t)
                    finite.append((ty,spec,d,J,N,t,floor))
                    assert ub<floor,(ty,spec,d,J,N,t,ub,floor)
    print('Verified the uniform bound h<30 and',len(finite),'terminal signed-row tests.')
    print('Complement trace and norm',Counter((d,J,N) for _,_,d,J,N,_,_ in finite))
    print('Tail subsets using the mesh',tail_refined)
    from pathlib import Path
    import json
    from sympy import Matrix, Rational, zeros
    base = Path(__file__).parent
    path = base.parent/'rank6_atlas_crosswalk.json'
    if not path.exists():
        path = base/'source/rank6_atlas_crosswalk.json'
    data = json.loads(path.read_text())
    hits = []
    for row in data['modeled']+data['unresolved']:
        matrices = [Matrix(t) for t in row['N']]
        f = sum((t*t.T for t in matrices),zeros(6)).charpoly().as_poly()
        factors = f.factor_list()[1]
        if sorted((k.degree(),mult) for k,mult in factors) != [(2,1),(4,1)]:
            continue
        roots = sorted((lo,hi,k.degree()) for k,_ in factors
                       for (lo,hi),_ in k.intervals(eps=Rational(1,10**7)))
        assert all(hi<roots[-1][0] for _,hi,_ in roots[:-1])
        if roots[-1][-1] == 4:
            poly = next(k for k,_ in factors if k.degree()==2)
            assert poly.all_coeffs() == [1,-10,20]
            hits.append(row['id'])
    assert hits == ['R6_2_127']


if __name__=='__main__':
    verify()
