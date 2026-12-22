"""Conductor fifteen, complex third rotation at the nine.

Verify the short list of columns and the rational separating inequalities.
An entry containing a square root is bounded outwards by rational numbers.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt


def upper_sqrt(q):
    return F(isqrt(int(q * 10**24)) + 1, 10**12)


def square(z):
    x, y = z
    return x*x+3*y*y


def columns():
    """Numbers here represent x + y sqrt(-3)."""
    for a, v, w, m, n in product([0,2], range(-3,4), range(6), range(4), [-3,0,3]):
        if (v-w) % 2 or not (m-n) % 2:
            continue
        e = F(3*v,2), F(w,2)
        M = F(3*m), F(n)
        j = (9-4*e[0]-M[0])/2, (-4*e[1]-M[1])/2
        b = tuple(4*x-a*y for x,y in zip(e,j))
        if (4*square(e) + square(M) + 2*square(j)
            + square(b)/(4 + 2*a - F(3,2)*a*a) <= 81):
            yield a,v,w,m,n


class Form(tuple):
    def __neg__(self):
        return Form(-x for x in self)

    def __add__(self, other):
        return Form(x+y for x,y in zip(self,other))

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, a):
        return Form(x*a for x in self)
    __rmul__ = __mul__

    def __truediv__(self, a):
        return self * F(1,a)


def dot(c, v):
    return sum(x*y for x,y in zip(c,v))


# s, Q, R; conductor-five diagonal; normalized cross; faithful pair;
# imaginary parts of its first two coefficients; constant.
S,Q,R,p,q,r,z,b,c,X,Y,Z,U,V,I = [
    Form(F(i==j) for j in range(15)) for i in range(15)]
EQ = (S+p+X, Q+q+Y, S+z, Q+b)
RHS = F(0), F(0), F(23,36), F(8,9)
C4 = R+r+Z
small = (I*F(7,12)-R-c)/2
P = ((S+p-X)/4, (S-p-U)/4, (S-p+U)/4, (I*F(23,36)-S+z)/2)
T = ((Q+q-Y)/4, (Q-q-V)/4, (Q-q+V)/4, (I*F(8,9)-Q+b)/2)

TWO = [(1,1), (F(-1,2),1), (0,-1)]
THREE = [(1,1), (F(-1,3),1), (0,F(-1,2))]
roots = [F(22360679774, 10**10), F(22360679776, 10**10)]
assert roots[0]**2 < 5 < roots[1]**2
FIVE = [(s*a*j/u,-s*b*j/u,-s*a*k/u)
        for (a,b),(j,k),s,u in product(TWO,THREE,[-1,1],roots)]
TRIV = [(1,1,1), (F(-1,2),1,F(-1,2)), (F(-1,3),F(-1,3),1),
        (F(1,6),F(-1,3),F(-1,2)), (0,-1,0)]


def mode_bounds(L, rho, theta):
    assert theta > 0
    E, M = L[3:6], L[6:9]
    quadratic = min(dot(E,t)-(dot(M,t)-rho)**2/(8*theta) for t in FIVE)-theta
    x,y,h,u,v = L[9:14]
    faithful = -upper_sqrt(max([9*h*h] + [4*((a*x+d*v)**2+(a*u-d*y)**2)
                                         for a,d in TWO])/15)
    return quadratic + faithful


def lower(C, parameters):
    weights = [F(x,10000) for x in parameters]
    rho,theta=weights[4:]
    L = C
    for x,v in zip(weights, EQ):
        L -= x*v
    rhs = dot(weights,RHS)
    err = F(1,10**7) + abs(weights[2])*F(2,10**8) + abs(weights[3])*F(566,10**6)
    trivial = (dot(L[:3],(F(43,108),F(35,54),F(13,36)))+
               F(5,18)*min(dot(L[:3],v) for v in TRIV))
    return L[-1] + rhs + trivial + mode_bounds(L,rho,theta) - err


def initial():
    t = F(523,1000)
    L = S*F(-1,3)+Q/6 + p*F(2,3)+q*(t+F(1,6))-z-b*t+X*F(2,3)+Y*(t+F(1,6))
    # This is -[23/36+8t/9] up to the vacuum and z_+ errors.
    assert L == -EQ[2]-EQ[3]*t+EQ[0]*F(2,3)+EQ[1]*(t+F(1,6))
    margin = (F(23,36)+t*F(8,9)-F(5,108)+mode_bounds(L,F(366,1000),F(92,1000))
              - F(1,10**7)-F(2,10**8)-t*F(566,10**6))
    assert margin > F(9,10000)
    print('2s-Q exclusion margin >', F(9,10000))


# Four multipliers, rho, theta, in ten-thousandths.
WEIGHTS = [
    (-25283,-24229,41597,25282,14205,5137),
    (-10913,-10293,10913,10294,3935,984),
    (-42487,-41487,52487,31487,18494,3823),
    (-117167,-116173,110761,119927,60673,14603),
    (-66812,-39308,90993,31183,29541,8919),
    (-2000,-5992,0,8492,3094,774),
    (-34473,-32934,27723,35434,18131,4377),
    (-6533,-7444,5625,9836,3916,1411),
    (-29291,-30487,33791,25487,14869,3264),
    (-10952,-5964,13830,3462,3782,946),
    (-42003,-33202,54753,30702,19843,5725),
    (-16732,-13783,18869,11277,7868,1727),
    (-9106,-8311,18162,1284,3230,494),
]


def run():
    exceptional = {row for row in columns() if row[1]}
    assert exceptional == {(a,1,1,m,n) for a in (0,2)
                           for m,n in ((1,0),(0,-3))}
    initial()
    tangent=[1,3,F(3,4),2]
    low=[F(x,100) for x in (80,270,45,90)]
    high=[F(x,100) for x in (115,510,85,300)]
    lower_T,upper_T=I/9,I/9
    for x,y,t,l,h in zip(P,T,tangent,low,high):
        lower_T += 2*t*y-t*t*x
        upper_T += (l+h)*y-l*h*x
    targets=[C4,C4+2*small,C4+4*small,lower_T,-upper_T]
    targets += [y-l*x for x,y,l in zip(P,T,low)]
    targets += [h*x-y for x,y,h in zip(P,T,high)]
    bounds=[F(x,1000) for x in (494,830,870,1770,-2550)] + [F(1,100)]*8
    assert len(targets)==len(WEIGHTS)==len(bounds)
    for i,(C,w,k) in enumerate(zip(targets,WEIGHTS,bounds),1):
        result=lower(C,w)
        print('Bound',i,'>',F(int(10**5*result)-1,10**5))
        assert result > k


if __name__=='__main__':
    run()
