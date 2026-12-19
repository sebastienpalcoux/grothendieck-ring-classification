"""A positive indicator evaluation at a signed four, discriminant eight."""
from fractions import Fraction as Q
from signedtwelve import values


def minimum(F):
    """Unconstrained minimum of a positive definite affine quadratic."""
    a=F(0,0)
    b=(F(1,0)-F(-1,0))*Q(1,2)
    c=(F(0,1)-F(0,-1))*Q(1,2)
    d=F(1,0)-a-b
    e=F(0,1)-a-c
    h=F(1,1)-a-b-c-d-e
    assert d>0 and 4*d*e>h*h
    return a-(e*b*b+d*c*c-h*b*c)/(4*d*e-h*h)


def options():
    for g in (4,8,9,16,18,25,32):
        x=Q(3,4)-Q(1,g)
        for b in values(g,False):
            z=Q(1,2)-Q(b,g)
            if z<=0 or 2*Q(b,g)**2+z*z/3>Q(1,2):continue
            if Q(b*b,g)+z*z/x>7:continue
            yield g,b,x,z


def feasible(x,z,u=None,O=0):
    # u = static excess in a block with a single supplementary pair,
    # None if that condition has not been imposed.
    lam=Q(3,5) if O else Q(0)
    for j in range(26):
        r=Q(j,50)
        def form(t,p):
            cost=2*lam*O+(1-lam)*Q(678,10)*t*t
            cost+=(1-r*r)*((Q(1,2)-t)**2+t*t+p*p+(x-t-p)**2)
            if u is None:
                return cost+(z+r*x)**2/3
            return cost+((1+r)*p-u)**2+(z-p+u+r*(x-p))**2/2
        if minimum(form)>Q(1,2):return False
    return True


def run():
    first=[]
    last=[]
    for g,b,x,z in options():
        if not feasible(x,z):continue
        first.append((g,b))
        assert x+z>=Q(3,4)
        assert g==4 or b>=1
        assert not feasible(x,z,O=Q(1,16))
        if g!=4:assert not feasible(x,z,Q(0))
        u=Q(b-1,g)
        if feasible(x,z,u):
            last.append((g,b))
            assert not feasible(x,z,u,Q(32,1000))
    print("Positive signed four at eight:",first,"then",last)
    assert first==[(4,0),(8,2),(16,6),(18,6),(18,8),(32,14)]
    assert last==[(8,2),(16,6),(18,6),(18,8)]


if __name__=="__main__":
    run()
