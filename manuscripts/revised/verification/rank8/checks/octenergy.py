"""Power estimates for the signs of the second indicators in degree eight."""
from fractions import Fraction as F
from itertools import product
from sixpositive import up
from octthird import profiles, bound, R, ids
from octic import orders
from functools import lru_cache

I = range(7)
tiny = F(1,10**9)
zero = (0,)*7
grid = ((3,2,1),(6,4,2),(2,0,0),(24,12,12),(16,6,0),(2,1,0),
        (4,3,1),(0,2,0),(6,2,2),(8,3,0),(6,3,0),(6,2,0))


def rot(A,k):
    a,b = A
    assert k%2==0
    return ((a,b),(-b,a),(-a,-b),(b,-a))[k//2%4]


def norm(A):
    return sum(x*x for x in A)


def lin(A,x,B,y):
    return tuple(x*a+y*b for a,b in zip(A,B))


def cost(d,t,u,A,B,z):
    # A and B are Gaussian rational multipliers for p and y.
    def H(X,Y):
        if d%2==0:
            return max(norm(X),4*norm(Y))
        Z = rot(Y,t)
        return max(norm(lin(X,1,Z,1)),norm(lin(X,F(-1,2),Z,1)),norm(Z))
    if u is None:
        return up(max(H(A,B),9*z*z/4)/d)
    C = rot((z,0),u)
    return up(max([z*z]+[H(lin(A,k,C,1),lin(B,k,B,0)) for k in (1,F(-1,3))])/d)


@lru_cache(None)
def M(n):
    return tuple(tuple(sum((8//q)*x*y for q,x,y in zip(orders(n),g,h))%8
                       for h in ids(n)[1:]) for g in ids(n)[1:])


def lower(n,ds,A,B,W,t=0):
    x,y,h = map(F,W)
    assert h>=0
    v = sum(A)+sum(B)+x+y+t-h/7
    for i,(d,e,u) in enumerate(ds):
        def trans(x,V):
            b = (x,0)
            for j in I:
                b = lin(b,1,rot((V[j],0),M(n)[i][j]),1)
            return b
        v -= cost(d,e,u,trans(x,A),trans(y,B),h+t)
    return v/8-tiny


def upper(n,ds):
    def best(A,B):
        return max(lower(n,ds,A,B,[F(k,2) for k in Z]) for Z in grid)
    val = 0
    for j in I:
        c = tuple(int(i==j) for i in I)
        p = best(c,zero)
        y = max(-best(zero,c),-best(zero,tuple(-v for v in c)))
        assert p>0
        val += y*y/p
    return val


def under(n,ds,t,vec,x,y):
    V = [F(v,100) for v in vec]
    return lower(n,ds,[-u*u for u in V],[2*u for u in V],(F(x,100),F(y,100),0),t)


def equal_bound(l,t):
    return 7-30*l-12*(up(l*(1-6*l))-tiny)+t*l


def run():
    rows = []
    for n,ds in profiles():
        if n==8:
            continue
        c,a,b = ds[0][0],ds[1][0],ds[2][0]
        label = (c,a,b)
        if label not in ((13,15,195),(17,15,255),(33,15,55),
                         (5,17,85),(28,20,35),(21,12,28)):
            continue
        val = upper(n,ds)
        l = F(10**4*bound(ds)//R-1,10**4)
        assert val<8-(up(6*(1-l))-up(l)+tiny)**2-tiny
        rows.append((label,int(10**4*l),int(1000*val)+1))
        def verify(t,vec,x,y,target,a,b):
            low = under(n,ds,t,vec,x,y)
            goal = F(target,1000)
            assert low>goal>max(equal_bound(a,t),equal_bound(b,t))+tiny
            return int(low*1000)
        if c==13:
            assert l>=F(1146,10000)
            print("Power 14",verify(14,[120,70,70,50,80,140,200],
                    2780,1620,2900,F(1146,10000),F(13,100)))
        if c in (13,17):
            if c==17:
                assert l>F(13,100)
            print("Power 4",c,verify(4,[95,103,82,63,89,114,155],
                    1044,692,1610,F(13,100),F(1,7)))
        if c==21:
            assert l>=F(1285,10000)
            print("Power 6",verify(6,[90,40,90,130,110,90,150],
                    1710,930,1890,F(1285,10000),F(1,7)))
    assert len(rows)==6
    print("Octic second signs",rows)


if __name__=="__main__":
    run()
