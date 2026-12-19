"""A lower bound on a single real logarithm in the positive sextic fields."""
from fractions import Fraction as Q
from sextic_units import DATA, cubic_roots
from octic_units import I, ilog
from octic_rays import inverse, dot
from quartic_field import reduce_basis

BITS = 800
fields = [(5,7),(5,9),(8,7),(13,13),(21,7)]


def verify(d,b,P,U):
    rho = cubic_roots(b,tuple(P))
    A = []
    for i in range(6):
        r = rho[i%3]
        vals = []
        for a,h,u,v,w,y,z in U:
            q = (h+u*r+v*r*r+(-1)**i*I(d).sqrt()*(w+y*r+z*r*r))/a
            lo,hi = ilog(q,BITS)
            assert hi-lo<=2 and max(abs(lo),abs(hi))<6<<BITS
            vals.append(lo)
        A.append(vals)
    R = inverse(A[:5])
    assert max(sum(abs(t) for t in row) for row in R)*2**BITS < 4
    B = [tuple(int(i==j) for j in range(5))+(t,) for i,t in enumerate(A[0])]
    QF = reduce_basis(B,lambda x,y:Q(dot(x,y)))
    n = min(QF[i][i] for i in range(5))
    assert n > 1<<300
    return int(n).bit_length()


def run():
    D = {(d,b):(P,U) for d,b,P,U in DATA}
    for d,b in fields:
        print("Sextic separation",d,b,verify(d,b,*D[d,b]))


if __name__=='__main__':
    run()
