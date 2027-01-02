"""Two short numerical checks displayed in the manuscript."""
from common import Q
from uniform_quadratic import Field


def fourth():
    f = Field(5,3)
    def moment(pairs):
        return Q(1,4)+sum(Q(r*f.C[7*h],120) for h,r in pairs)
    R = moment([(6,1),(2,12),(2,12)])
    T = moment([(0,1),(1,60),(4,4)])
    assert (R,T)==(4992457,23695) and (R-T)%4==2
    print("Quadratic descent at five, fourth powers",int(R),int(T))


def cyclic():
    vals=[]
    for b in range(4):
        a=12-4*b
        size=1+a+b
        if size<5:continue
        norm=9+24+2*a+3*b
        assert norm*2>91
        vals.append((size,norm))
    print("Cyclic case, size and squared norm lower bound", vals)


if __name__=='__main__':
    fourth()
    cyclic()
