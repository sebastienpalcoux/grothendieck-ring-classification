"""Two local Weyl comparisons in the final field of degree six."""
from collections import Counter
from fractions import Fraction as F
from sixmode import columns, up

R5 = up(5)
tiny = F(1, 10**10)
two = ((1,1),(-F(1,2),1),(0,-1),(0,0))
three = ((1,1),(-F(1,3),1),(0,-F(1,2)),(0,0))

# x,y,z,alpha,beta,h,lambda,gamma_0,gamma_1. The center at
# frequency 2 is gamma_0 + sqrt(-3)*gamma_1.
def row(*args):
    return tuple(F(a,10000) for a in args)


fixed = (
    row(5700,2050,2250,7950,2050,-3680,F(12500,9),-30,543),
    row(4885,2037,3077,2258,-1266,137,352,-139,665),
    row(5632,2065,2304,8461,-533,-1471,1745,-27,595),
    row(5361,1925,2714,4771,2021,-3349,757,-78,508),
    row(6465,2396,1139,39101,11191,-8220,8325,113,494),
    row(6139,2202,1658,16360,5207,-6397,3213,53,523),
)
moving = (
    row(6500,2500,1000,7500,2500,-5000,F(62500,63),0,0),
    row(6651,3022,327,15296,320,-4006,3027,0,0),
)


def root5(x):
    return x*(R5 if x>=0 else R5-tiny)


def quadratic(W):
    x,y,z,alpha,beta,h,l,_,_ = W
    assert l>0 and z>=0
    return up(F(1,5))*max((z-x)*p-y*q+l+(alpha*p+beta*q-h)**2/(12*l)
                          for a,b in two for s in (-1,1)
                          for p,q in [(a*s,-b*s)])


def costs(W,fix):
    x,y,z,_,_,_,_,g,k = W

    def value(j,a,b,t,r):
        return t*x*a+(-1)**(j+1)*(t*y*b+r*z*a)/2,(t*y*b-r*z*a)/2

    # The two coordinates above are rational in the basis 1,sqrt(-3).
    def local(j):
        d = 7 if j==2 else 35
        if fix:
            def loss(A,B):
                if j==2:
                    return (A-g)**2+3*(B-k)**2
                return A*A+3*B*B+5*(g*g+3*k*k)+root5(2*A*g-6*B*k)
            M = max(loss(u*A,u*B) for a,b in two
                    for A,B in [value(j,a,b,1,1)]
                    for u in (1,-F(1,5) if j==2 else -1))
            return 2*up(M/d)
        assert not g and not k
        m,n,r0,_ = [max(up((A*A+3*B*B)/d) for a,b in two
                      for A,B in [value(j,a,b,t,r)]) for t,r in three]
        assert max(n,r0)<=m
        return 2*max((3*m+n)/4,(2*m+r0)/3)

    return local(1)+local(2),quadratic(W)


def line(W,fix):
    x,y,z,alpha,beta,*_ = W
    L,M = costs(W,fix)
    def upper(R,zmax):
        _,_,_,_,_,_,w,e,T,d = R
        return (L+M+6*z*zmax+tiny
                +root5(-alpha*e-beta*d)-(x+z)*(1-w)-y*(1-T))
    return upper


def run():
    for W,fix,gap in [(fixed[0],True,F(24,10000)),(moving[0],False,F(60,1000))]:
        x,y,z,alpha,beta,*_ = W
        assert x+z==alpha and y==beta
        assert x+y+z/7-sum(costs(W,fix))-F(1,10**7)>gap
        assert 2*alpha/300000+2*beta*up(F(8,300000))<gap
    A = [R for R in columns(5,7,F(47,1000),300000)
         if R[5]==5*R[1]**2 and R[1]%5==0 and R[1]%3]
    assert max(R[6]+R[8] for R in A)<=F(2,5)
    print("Final sextic first tests", sorted(Counter(R[0] for R in A).items()))
    for rows,fix in [(moving,False),(fixed,True)]:
        B = A
        for W in rows:
            test = line(W,fix)
            B = [R for R in B if test(R,F(1,7)+F(1,2**36))>=0]
            print("Local comparison",int(fix),*(1+int(10**6*c) for c in costs(W,fix)),len(B))
        print("Final sextic",int(fix),[R[:4] for R in B])
    assert line(fixed[2],True)(A[1],F(10527,10**5))<-F(6,10000)


if __name__=="__main__":
    run()
