"""Two dyadic compressions at a common sixteen, with rational costs."""
from fractions import Fraction as F
from itertools import product
from math import lcm
from sixpositive import up

types = [(1,1),(-F(1,2),1),(0,-1),(0,0)]
third = [(1,1),(-F(1,3),1),(0,-F(1,2)),(0,0)]


def grids(v):
    # First column (a,b,c,h,c,b)/16. The supplementary entries are v/16.
    for a,b,c in product(range(-16+v%2,17,2),repeat=3):
        h = 16-2*v-a-2*b-2*c
        if abs(h)>16 or (a-c)%4 or (h-b)%4:
            continue
        if (a*a+2*b*b+2*c*c+h*h+2*v*v)%16:
            continue
        yield (F(a+b-c-h,16),F(a-b-c+h,16),F(a-2*b+2*c-h,16))


def possibilities(s,y):
    # s = m1 - m2/2, y = m1 + m2 - m3
    if y is None:
        # No constraint on y. Take all remaining mass on type three.
        ends = [max(0,-2*s),2*(1-s)/3]
    else:
        ends = [max(0,-2*s,2*(y-s)/3),(1+y-2*s)/3]
    if ends[0]>ends[1]:
        return
    for m in ends:
        a = s+F(m,2)
        c = 1-a-m if y is None else a+m-y
        assert min(a,m,c,1-a-m-c)>=0
        yield a,m,c


def costs(d,b,j,x,y,z):
    # Twice the real parts of eta(2), eta(3), eta(2)/eta(3).
    c,r,t = {5: [(1,1,-1),(-1,-1,-1),(-2,-2,2)],
             13:[(1,-1,-2),(-1,-1,2),(-2,2,-2)]}[d][j-1]
    n = [lcm(d,b),b,d][j-1]
    def square(A,B,C):
        return A*A+B*B+C*C+c*A*B+r*A*C+t*B*C
    return [up(F(max(square(x*a*m,y*q*m,z*a*l) for m,l in third),n))
            for a,q in types[:3]]


def run():
    G = [g for g in grids(1) if min(g)>=-F(1,2) and max(g)<=1]
    assert len(G)==7
    J = [g for g in grids(2) if min(g)>=-1 and max(g)<=1]
    for d,b,v,x,y,z,indices in [
            (5,7,0,2,1,1,range(7)),(13,13,0,2,1,1,range(7)),
            (5,7,2,2,1,1,range(7)),(13,13,2,2,1,1,range(7))]:
        C = [costs(d,b,j,x,y,z) for j in (1,2,3)]
        maxima = []
        count = []
        for i in indices:
            bounds = []
            for row in (J if v==2 else [(None,)*3]):
                M = F(0)
                for mu,a,h,t in zip((2,2,1),C,G[i],row):
                    vals = [sum(u*w for u,w in zip(a,p)) for p in possibilities(h,t)]
                    if not vals:
                        break
                    M += mu*max(vals)
                else:
                    assert M+F(1,10**7)<F(7,8)*(x+z)+y*(1-F(v,8))-6*z*F(12122,100000)
                    bounds.append(M)
            maxima.append(int(1000*max(bounds))+1)
            count.append(len(bounds))
        print("Common sixteen",d,b,v,(x,y,z),count,maxima)


if __name__=="__main__":
    run()
