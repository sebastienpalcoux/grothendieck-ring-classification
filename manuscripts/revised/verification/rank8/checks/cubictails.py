"""Positive double cubic spectrum. Large companion and large rational pair."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd

from cubic import Cubic
from cubicsmall import ellipsoid, sub
from integral import factors


def evaluations(f):
    if f%4==2 or f==5:
        return ()
    if f==4:
        return (0,)
    if f%2:
        return (1,)
    return [a for a in range(-f,f+1,2) if 3*a*a<=f*f and a*a<=8*f]


def tail():
    for f in range(4,72):
        for g in range(f,72):
            for a,b in product(evaluations(f),evaluations(g)):
                if f==g and a>b:
                    continue
                if Q(2+a,f)+Q(2+b,g)<=Q(9,8):
                    continue
                u,v = Q(a,f),Q(b,g)
                if 3*(u*u+v*v)+(1-u-v)**2/2<=1:
                    yield f,g,a,b


def mat(K,W):
    basis = (K.one,K.r,K.U)
    return tuple(K.tr(K.mul(W,K.mul(u,v))) for i,u in enumerate(basis)
                 for v in basis[i:])


def scale(t,x):
    return tuple(t*y for y in x)


def proj(K,v):
    return (3*K.tr(K.mul(v,v))-K.tr(v)**2)//2


def square_bound(x):
    return max(0,abs(x)-Q(3,50))**2


def choices(K,W,M,C):
    m = Q(K.tr(W),M)
    H = tuple(M*a//C for a in K.adjoint(W))
    assert K.mul(W,H)==(M,0,0)
    for x in ellipsoid(mat(K,W),8*M):
        if any(z%2 for z in sub(K.mul(x,x),H)):
            continue
        Y = K.mul(W,x)
        # Both choices of a generator suffice for this exclusion.
        if M%2 and Y not in (K.sigma(W),K.sigma(K.sigma(W))):
            continue
        r = Q(K.tr(Y),M)
        if square_bound(1-r)+4*Q(proj(K,Y),M*M)>Q(4,7):
            continue
        z = sub(Y,scale(-2,W))
        if square_bound(3-2*m-r)+4*Q(proj(K,z),M*M)>Q(12,7):
            continue
        yield x


def companion(K,limit,bits):
    # Return all primitive W with Tr W < limit*C^(1/3),
    # retaining only the weaker trace-product test after the bit bound.
    for W,R,S,C,g,num in K.shapes(bits,1<<bits,True):
        if R*S<3*limit*C:
            yield W,R,S,C,num


def largepair():
    K = Cubic(7)
    for W,R,S,C,_ in companion(K,100,9):
        for M in range(R+1, min(512,3*100*C//S+1)):
            if M**3%(49*C) or M**3<4*49*C:
                continue
            if 3*100**2*C-2*100*M*S+M*M*R<=0:
                continue
            if 100**3*C-100**2*M*S+100*M*M*R-M**3<=0:
                continue
            low = Q(999,1000)-Q(R,M)
            if low<=0 or 7*(low**2/4+Q(R*R-3*S,M*M))>1:
                continue
            if (W,M)!=((1,1,1),14):
                assert not list(choices(K,W,M,C))
            yield W,M


def logarithm(K,q,z):
    mod = q**3

    def mul(x,y):
        return tuple(t%mod for t in K.mul(x,y))

    r = K.one
    for e in bin(q**3-1)[2:]:
        r = mul(r,r)
        if e=='1':
            r = mul(r,z)
    d = sub(r,K.one)
    assert all(x%q==0 for x in d)
    d = tuple(x//q for x in d)
    return tuple((x-q*pow(2,-1,q**2)*y)%q**2 for x,y in zip(d,mul(d,d)))


def local():
    for c in (7,9,13,19):
        K = Cubic(c)
        extra = {q for _,R,S,_,_ in companion(K,1<<19,22)
                 for q,e in factors(gcd(R,S)) if q%3==1 and q!=K.p}
        alone = {7:{61},9:{7},13:set(),19:{67}}[c]
        tests = []
        for q in sorted(extra|alone):
            a,b = [logarithm(K,q,z) for z in (K.U,K.V)]
            t = gcd(q**2,*(a[i]*b[j]-a[j]*b[i] for i,j in combinations(range(3),2)))
            assert t in (1,q)
            tests.append((q,t))
        print("Double cubic, local",c,sorted(extra),tests)


def run():
    print("Double cubic, indicator tests at large H",list(tail()))
    print("Double cubic, H below 100 for large rational pair",sorted(largepair()))
    local()


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
