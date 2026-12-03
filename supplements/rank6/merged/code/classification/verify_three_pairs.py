"""Exact arithmetic certificate for the three irrational pairs at rank six."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import reduce
from itertools import product, combinations_with_replacement
from math import gcd, isqrt


HALF = Q(1, 2)
SQRT5_INVERSE_UPPER = Q(447213595499958, 10**15)
assert 5*SQRT5_INVERSE_UPPER**2 > 1


def valid_pair(trace, difference, ordinary, exclusive):
    """F=(trace+difference*sqrt(5))/2; return mass and gap/sqrt(5)."""
    if Q(trace).denominator != 1 or Q(difference).denominator != 1:
        return None
    L, b = int(trace), int(difference)
    if (L-b) % 2 or L <= 0 or b < 0:
        return None
    N = (L*L-5*b*b)//4
    if N <= L or L*L % N or ordinary and (not b or L % 5):
        return None
    if exclusive and (L % 5 or b % 2 or (L//5-b) % 4):
        return None
    return Q(L,N), Q(b,N), L, b


def bounded(ordinary, exclusive):
    for L in range(1,401):
        for b in range(min(L//2,(400-L)//2)+1):
            if 5*b*b <= (400-L)**2:
                pair = valid_pair(L,b,ordinary,exclusive)
                if pair and 0 < pair[0] < HALF:
                    yield pair


def from_mass_gap(mass, reduced_gap, ordinary, exclusive):
    denominator = mass*mass-5*reduced_gap**2
    if reduced_gap < 0 or denominator <= 0:
        return None
    return valid_pair(4*mass/denominator, 4*reduced_gap/denominator,
                      ordinary, exclusive)


def normalized_gaps():
    a, b = 2, 0
    while True:
        yield Q(b,a+2)
        a, b = (3*a+5*b)//2, (a+3*b)//2


def bigger(pair, other):
    """Sign of (L1-L2)+(b1-b2)*sqrt(5) by integers alone."""
    a, b = pair[2]-other[2], pair[3]-other[3]
    if not b:
        return a > 0
    if b > 0:
        return a >= 0 or 5*b*b > a*a
    return a > 0 and a*a > 5*b*b


def solve_relation(result, common, J, V, s, t, c, sign, budget):
    """Solve s*r_n + sign*t*r_m=c with 5[(s*r_n)^2+(t*r_m)^2]<=budget."""
    if not c and sign == -1 and s == t:
        if common == 'short':
            assert J == V
        if 2*s*s <= budget:
            result[(common,'line')].add(J[2:])
            return
        for R in normalized_gaps():
            if 10*s*s*R*R > budget:
                return
            D = from_mass_gap(s,s*R,True,True)
            if D and bigger(D,J):
                result[(common,'finite')].add((D[2:],J[2:]))
    limit_coefficient = s+sign*t
    assert c or limit_coefficient
    for R in normalized_gaps():
        for d, z in ((s*R, sign*(c-s*R)), (c-sign*t*R, t*R)):
            if 5*(d*d+z*z) > budget:
                continue
            D = from_mass_gap(s,d,True,True)
            U = from_mass_gap(t,z,False,True)
            if D and U and bigger(D,J):
                result[(common,'finite')].add((D[2:],J[2:]))
        # Beyond this exponent both normalized gaps lie between R and hi.
        hi = SQRT5_INVERSE_UPPER
        if abs(limit_coefficient*hi-c) > (s+t+abs(limit_coefficient))*(hi-R):
            return
        assert hi-R > Q(1,10**14), 'Increase the precision of the endpoint'


def arithmetic():
    result = defaultdict(set)
    for common in ('short','J','D'):
        for J in bounded(True, common == 'short'):
            q, j, L, b = J
            s = HALF-q
            if common == 'short':
                for V in bounded(False,True):
                    h, v, _, _ = V
                    budget = Q(3,20)-5*(j*j+v*v)
                    if budget <= 0:
                        continue
                    for i, l, sign in product((1,-1),repeat=3):
                        solve_relation(result,common,J,V,s,HALF-h,
                                       i*j+l*v,sign,budget)
            if common == 'J':
                budget = Q(1,10)-5*j*j
                if budget <= 0:
                    continue
                for c, sign in product((Q(0),Q(1,5),Q(-1,5)),(1,-1)):
                    solve_relation(result,common,J,None,s,s,c,sign,budget)
            if common == 'D':
                for R in normalized_gaps():
                    if (1-5*R*R)*((L*L-5*b*b)//4)*s*s < 4:
                        break
                    D = from_mass_gap(s,s*R,True,False)
                    if not D or not bigger(D,J):
                        continue
                    for v in (j,Q(1,5)-j,j-Q(1,5),Q(1,5)+j):
                        if (from_mass_gap(q,v,False,True)
                                and 5*(s*s*R*R+j*j+v*v) <= Q(1,10)):
                            result[(common,'finite')].add((D[2:],J[2:]))
    assert result[('short','line')] == {(20,4)} and result[('J','line')] == {(15,3)}
    isolated = set().union(*(v for (common,kind),v in result.items() if kind=='finite'))
    assert isolated=={((60,24),(30,6)), ((80,32),(20,4)), ((140,60),(60,20))}
    print('Exactly three isolated profiles and two matched lines.')


def sphere(n):
    for x in range(-isqrt(n//2),isqrt(n//2)+1):
        for y in range(-isqrt(n-2*x*x),isqrt(n-2*x*x)+1):
            r = n-2*x*x-y*y
            for z in sorted({isqrt(r),-isqrt(r)}):
                if z*z == r:
                    yield x,y,z


def frames(k):
    out = set()
    for b in sphere(k):
        for a in sphere(5*k-8):
            if 2*a[0]*b[0]+a[1]*b[1]+a[2]*b[2] != k:
                continue
            if any((x-y)%2 for x,y in zip(a,b)) or (a[1],b[1])>(a[2],b[2]):
                continue
            p,q,r = a
            x,y,z = b
            w = [q*z-r*y,2*(r*x-p*z),2*(p*y-q*x)]
            divisor = reduce(gcd,w)
            if not divisor:
                continue
            w = [i//divisor for i in w]
            if min(w) < 0:
                w = [-i for i in w]
            if min(w) < 0:
                continue
            s = HALF-Q(1,k)
            h = [-Q(i-j,2*k*s) for i,j in zip(a,b)]
            if any(not v and (l.denominator!=1 or l<=1) for l,v in zip(h,w)):
                continue
            out.add((a,b,tuple(w),tuple(h)))
    return out


def dot3(a,b):
    return 2*a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def rows(pair, perron=False):
    L, h = pair
    for a,b in product(sphere(L-8),sphere(L//5)):
        if dot3(a,b)!=h or any((x-y)%2 for x,y in zip(a,b)):
            continue
        if perron:
            if any(y<0 or (x<=2 and (x-2)**2>=5*y*y) for x,y in zip(a,b)):
                continue
        yield a,b


def multiply(z,w):
    a,b = z
    c,d = w
    return a*c+5*b*d, a*d+b*c


def full(a,b):
    return list(zip((2,2,a[0],*a),(0,0,b[0],*b)))


def cubic_trace(row, indices, pair):
    L, h = pair
    v = (1,0)
    for i in indices:
        v = multiply(v,row[i])
    return Q(multiply(v,(L,-h))[0],2*(L*L-5*h*h))


def integral_tables(D,J):
    short = [(2,0),(-2,0),(1,1),(-1,-1),(0,0),(0,0)]
    good = []
    for (A,B),(a,b) in product(rows(D,True),rows(J)):
        if dot3(A,a)!=-8 or any((dot3(B,b),dot3(A,b),dot3(a,B))):
            continue
        for indices in combinations_with_replacement(range(2,6),3):
            coefficient = (cubic_trace(full(A,B),indices,D)
                           + cubic_trace(full(a,b),indices,J)
                           + cubic_trace(short,indices,(10,2)))
            if coefficient.denominator!=1 or coefficient<0:
                break
        else:
            good.append((A,B,a,b))
    return good


def check():
    arithmetic()
    assert frames(3) == {
        ((-1,-2,1),(-1,0,1),(1,0,2),(0,2,0)),
        ((1,-2,-1),(1,0,-1),(1,0,2),(0,2,0))}
    assert frames(4) == {
        ((-1,-1,3),(-1,1,1),(1,1,1),(0,1,-1)),
        ((1,-3,1),(1,-1,-1),(1,1,1),(0,1,-1))}
    print('Verified the four possible character frames.')
    for D,J in [((60,24),(30,6)), ((80,32),(20,4)), ((140,60),(60,20))]:
        assert not integral_tables(D,J)
    product_rows = integral_tables((30,6),(15,3))
    assert len(product_rows)==2
    a,b = product_rows
    assert all((x[0],x[2],x[1])==y for x,y in zip(a,b))
    print('The unique integral solution is the realized Fibonacci–Rep(S3) product.')


if __name__ == '__main__':
    check()
