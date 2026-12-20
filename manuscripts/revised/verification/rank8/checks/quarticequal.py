"""Four rational eights. Integral trace forms at two and remaining fields."""
from itertools import product
from fractions import Fraction as F
from quarticfour import ds, high, prices, split
from quartic_field import Field, integral_basis, ONE
from quarticprime import det
from freestatic import signs, bound


def basis(d):
    k=Field(d)
    b=list(integral_basis(d))
    z=det(b)
    for i in range(4):
        if abs(det(b[:i]+[ONE]+b[i+1:]))==abs(z):
            b[0],b[i]=ONE,b[0]
            break
    z=det(b)
    assert b[0]==ONE and z

    def coords(v):
        r=[det(b[:i]+[v]+b[i+1:]) for i in range(4)]
        assert all(x%z==0 for x in r)
        return tuple(x//z for x in r)
    return [[coords(k.mul(x,y)) for y in b] for x in b],[
        [coords(k.orbit(x)[g]) for x in b] for g in range(4)]


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3]


def apply(A,y):
    return tuple(dot(x,y) for x in A)


def combine(x,A):
    return tuple(apply(u,x) for u in A)


def ramified(d):
    A,G=basis(d)
    B=list(product(range(4),repeat=4))
    # Squares do not change modulo eight on adding four.
    sq=[tuple(sum(y[i]*y[j]*A[i][j][k] for i in range(4) for j in range(4))
              for k in range(4)) for y in B]
    q=0
    for c in (0,1):
        for a in product(range(8),repeat=3):
            f=(4>>c,)+a
            if all(x%2==0 for x in f):continue
            Q=combine(f,A)
            if any(dot(f,w)%8==0 and any(dot(v,y)%2 for v in Q)
                   for y,w in zip(B,sq)):continue
            q+=1
            L=[apply(g,tuple(x<<c for x in f)) for g in G]
            lifts={tuple(dot(h,x)%2 for h in L)
                   for x in product(range(2),repeat=4)}
            for y,w in zip(B,sq):
                if dot(y,L[0])%4!=2 or dot(w,L[0])%8!=4:continue
                if any(dot(y,h)%4!=2 or dot(w,h)%8!=4 for h in L[1:]):continue
                assert tuple(((6-dot(y,h))//4)%2 for h in L) not in lifts
    return q


def run():
    s=F(1,2)
    left=[]
    for p in high():
        assert not prices(p,s,1,s,F(16,33))
        cap=F(16,33) if split(p) else F(1,6)
        if not prices(p,s,0,s,cap):continue
        d=ds(p)
        if any(x%2==0 for x in d):
            print("  ramified",d,"primitive forms",ramified(d))
        elif split(p):
            left.append(d)
            if d!=(5,13,65):assert not prices(p,s,0,s,F(1,6))
        else:
            assert d[1]==d[2] and d[0]%8==5
    print("Four rational eights after the local test",left)
    assert left==[(5,13,65),(5,17,85),(5,21,105),(5,33,165),
                  (13,17,221),(17,17,17)]
    B=[]
    for d in left[:-1]:
        for t in product("01X",repeat=3):
            if t.count("X")>1 or not signs(d,t):continue
            if any(bound(d,t,k)<6*999000 for k in range(-2,3)):continue
            B.append((d,"".join(t)))
    print("  biquadratic modes",B)
    assert B==[((5,13,65),"010"),((5,13,65),"01X"),((5,17,85),"001")]


if __name__=="__main__":run()
