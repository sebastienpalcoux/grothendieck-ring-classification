"""A Frobenius bound in degree four, conductor 20, static codegrees 5,8,8.

No numerical optimization at replay. Directions and rational multipliers below
are witnesses. The last check is a closed-interval computation.
"""
from itertools import product, combinations, permutations
from math import gcd, isqrt, lcm, prod
from collections import Counter
from functools import lru_cache

from common import Q, dot
from q_five_frames import frames
from quartic_r23_fields import Field, rays, minus, scale, ONE
from quartic_r23_dimensions import Dimension, moment_test
from quartic_high import h3, phases, upper

S = Q(11,20)
Q2 = Q(3,10)
ERR = Q(1,10**10)
WMAX = Q(8701,100000)
A = (1,-1,-1,0,0,1,1)
B = (1,-1,1,0,2,-1,0)
C = ((1,1,-1,2,0,-1,0),(1,1,1,-2,0,1,0))
TYPES = tuple((A,B,c) for c in C)
I = range(7)
TAIL = range(1,7)
LIMIT = 10**600
SMALL = Q(1,10**11)


def finite_range():
    K = Field((5,20,20))
    count = Counter()
    for w,n in rays(K,LIMIT,223,223):
        count['rays'] += 1
        adj = K.adjugate(w)
        h,r = divmod(5*adj[0],11*n)
        if r or (n*h**4) % (40**4):
            continue
        count['integral multiple'] += 1
        if K.sign(minus(scale(w,h),scale(ONE,10**60))) <= 0:
            continue
        if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):
            continue
        if any(v % n for g in K.orbit(adj) for v in K.mul(w,g)):
            continue
        D = Dimension(K,scale(w,h),n*h**4)
        assert D.s==S
        count['large'] += 1
        # The cyclic ray generator uses outward bounds. Separate the
        # exact box, but keep testing every preliminary survivor.
        orbit = K.orbit(D.w)
        if all(K.sign(minus(t,scale(ONE,b))) <= 0
               for t,b in zip(orbit,(LIMIT,223,223,223),strict=True)):
            count['exact box'] += 1
        # orbit[1] is the image under the unique involution j.
        u = D.units[1]
        assert K.mul(u,orbit[1]) == D.w
        assert (1-S+D.trace(K.mul(u,u))).denominator > 1
        assert not moment_test(D,(5,8,8))
    print('Quartic extra range',dict(count))
    assert count == {'rays':22869,'integral multiple':2284,'large':2060,'exact box':1094}


def first_bound():
    l,m = Q(15664,10000),Q(92918,100000)
    w0 = (l*S+m*Q2+S-sum(h3(*r,l,m) for r in phases((5,20,20))))/4
    assert w0-ERR > Q(7924,100000)
    assert Q(2814,10000)**2 < w0-ERR-Q(2,10**5)
    print('Quartic lower bound for W, rounded down', int((w0-ERR)*10**6),'/10^6')


def canon(t):
    a,b,c = (r[1:] for r in t)
    return min(tuple(sorted(zip(a,b,c))),tuple(sorted(zip(a,c,b))))


def projection(t):
    a,b,c=t
    return [[int(i==j)-Q(a[i]*a[j],5)-Q(b[i]*b[j]+c[i]*c[j],8)
             for j in I] for i in I]


def shapes():
    candidates = set()
    for (a,), (b,), (c,) in frames(((5,0),(8,0),(8,0))):
        if any((x-y)%2 for x,y in zip(b,c)):
            continue
        if not any([dot(r,(1,)+n) for r in (a,b,c)]==[1,2,2]
                   for n in product((-1,1),repeat=6)):
            continue
        for sign in product((-1,1),repeat=6):
            t=tuple(tuple(x*y for x,y in zip(r,(1,)+sign)) for r in (a,b,c))
            if all(min(r[1:])<0<max(r[1:]) for r in t):
                candidates.add(canon(t))

    def too_large(R):
        t=tuple((1,)+r for r in zip(*R))
        P=projection(t)
        for k in (1,2,3):
            for b in combinations(TAIL,k):
                gram = sum(P[i][j]-P[i][0]*P[j][0]/S for i in b for j in b)
                if gram < (Q(2814,10000)*k)**2:
                    return True
        return False
    keep = sorted(R for R in candidates if not too_large(R))
    print('Quartic oriented static frames',len(candidates),len(keep))
    assert len(candidates)==42 and len(keep)==4
    # Classification up to arbitrary signs on the six nonunit columns.
    allowed = {canon(t) for t in TYPES}
    for R in keep:
        t=tuple((1,)+r for r in zip(*R))
        # Each such frame is a signed copy of one of the two matrices.
        assert any(canon(tuple(tuple(x*y for x,y in zip(r,(1,)+sg)) for r in t)) in allowed
                   for sg in product((-1,1),repeat=6))
        # Dual witness for g >= 23/2 on this particular orthant.
        P=projection(t)
        def ok(b):
            norm=sum(b[i]*b[j]*(P[i][j]-P[i][0]*P[j][0]/S)
                     for i in TAIL if b[i] for j in TAIL if b[j])
            return 23*norm <= 2*sum(b)**2
        assert any(ok((0,)+u) for v in ((0,0,0,9,9,5),(0,0,0,9,12,2))
                   for u in sorted(set(permutations(v))))
    assert Q(2,23)+Q(2,10**5)+ERR<WMAX
    assert {R for R in keep if list(map(sum,zip(*R)))==[0,1,1]} == allowed


def prices():
    """Each row (c,d) certifies c dot (x,z,u,v,lambda) <= d.

    The coefficient lambda is that of the real third rotation at the
    quadratic mode. All bounds are for the slightly rotated basis.
    """
    h=upper(Q(1,20))
    for i,j,k,b in ((11,2,3,6),(1,1,1,1),(1,-2,1,2),(-1,-1,3,3)):
        l,m=Q(i,k),Q(j,k)
        assert h3(5,-1,-1,l,m)<=2*h*Q(b,k)+ERR
        yield (-2*l,0,-2*m,0,-1),2*h*Q(b,k)-l*S-m*Q2+ERR
    for a,b in ((12000,0),(18000,0),(13500,-6075),(180000,40000),
                (20000,0),(22500,10000),(100000,80000)):
        l,j=Q(a,10000),Q(b,10000)
        J=upper(max(l*l+(1+j)**2,(l/3)**2+(1-j/3)**2,1))
        for m,n in ((0,0),(5,0),(-5,0),(4,3),(3,4),(4,-3),(3,-4)):
            # multiplier for V is J*(m+in)/10, of modulus <=J/2.
            yield (2*l,2*j,J*m/5,J*n/5,1),2*J*h-S+ERR


def boxes():
    rows=list(prices())
    # Use a positive linear combination, in millionths. Charge the
    # rounding residual using the trivial bound 7 for all five entries.
    wit=(
        ((0,202703),(5,187863),(6,14840)),
        ((1,625000),(12,535268),(14,44866),(16,44866)),
        ((0,279565),(1,723200),(19,979069),(26,23696)),
        ((0,219340),(39,179245),(48,1449),(50,19323),(52,19323)),
        ((0,21355),(1,263379),(6,284734)),
        ((0,411414),(1,19616),(19,374199),(26,56831)),
        ((0,271642),(1,452736),(37,661443),(38,62935)),
        ((0,271642),(1,452736),(35,661443),(36,62935)))
    bounds=(-167,198,-49,149,8,72,37,37)
    for k,W in enumerate(wit):
        lhs=[0]*5
        rhs=0
        for i,c in W:
            a,b=rows[i]
            rhs+=Q(c,10**6)*(b+(4*WMAX if i>=4 else 0))
            for j in range(5):
                lhs[j]+=Q(c,10**6)*a[j]
        lhs[k//2] -= (-1 if k%2==0 else 1)
        assert rhs+7*sum(map(abs,lhs))<Q(bounds[k],1000), (k,rhs,lhs)
    # Mixed signs cannot attain this large a normalized projection.
    assert Q(58,10)-Q(72,1000)**2/Q(167,1000)-2*Q(173,1000)**2/Q(101,1000)>5
    assert (upper(6)-2*Q(2814,10000))**2 < 5
    print('Quartic coordinate bounds, thousandths',bounds)
    return rows


def det(M):
    if not M:
        return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in M[1:]])
               for j,x in enumerate(M[0]) if x)


def minor(P,i,j):
    return det([[P[u][v] for v in j] for u in i])


def divisibility(t):
    P=projection(t)
    # The primitive Pluecker vector of the kernel has Gram norm 80.
    div=gcd(*(det([[row[j] for j in I0] for row in t]) for I0 in combinations(I,3)))
    assert div==2
    d=5*8*8//(div**2)
    def g(i,j):
        x=d*minor(P,i,j)
        assert x%1==0
        return int(x)
    m=lcm(40,*(P[i][i].numerator for i in TAIL),
          *(g(z,z) for z in combinations(TAIL,3)))
    L=1
    for i,j in combinations(combinations(TAIL,2),2):
        x,y,c=g(i,i),g(j,j),g(i,j)
        wedge=d*g(i+j,i+j)
        F=(x*y+c*c-wedge)**2-4*x*y*c*c
        assert x > 0 and y > 0 and F
        L=lcm(L,F)
    assert m == 18480 and 0 < L < 10**29
    # If four full columns have all entries >= SMALL in magnitude,
    # their product of norms is >= N(D)^2 * SMALL^16.
    assert isqrt(LIMIT)*SMALL**16 > m**14 * L**2
    print('Quartic minor constants M,L',m,L)


def verify():
    finite_range()
    first_bound()
    shapes()
    planes=boxes()
    for t in TYPES:
        divisibility(t)
    from orthogonal import geometry
    geometry(planes)


if __name__ == '__main__':
    verify()
