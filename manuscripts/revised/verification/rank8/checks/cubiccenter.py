"""Reconstruct the first row and twists of the center of the cubic pair.

The field is Q(2 cos(4 pi / 7)) with its specified real embedding.
The triples in positions are 56 times the entries of the vacuum row.
"""
from itertools import combinations_with_replacement, product

from cubic import Cubic
from cubicsmall import columns, complete, gramlists, ellipsoid, sub, dot

K = Cubic(7)
Z = (1,4,4)
Y = (0,0,8)
H = tuple(K.tr(K.mul(v,w)) for i,v in enumerate((K.one,K.r,K.U))
          for w in (K.one,K.r,K.U)[i:])
D,G,U,V = dict(complete(gramlists(*columns(K,Z,56))))['pair']


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def scale(k,x):
    return tuple(k*a for a in x)


def square(x):
    return K.mul(x,x)


def size(x):
    return K.tr(square(x))


def divides(x):
    return any(x) and all(56*a%K.norm(x)==0 for a in K.adjoint(x))


def orbit(x):
    return (x,K.sigma(x),K.sigma(K.sigma(x)))


def positive(x):
    # The selected root lies between -446/1000 and -445/1000.
    u,v,w = x
    return min(10**6*u-1000*j*v+k*k*w for j,k in product((445,446),repeat=2))>0


def absolute(x):
    if positive(x):
        return x
    assert positive(scale(-1,x))
    return scale(-1,x)


def coefficient(q,h,g,B):
    # Multiplicities of the forgotten object, before division by 56.
    return tuple(K.tr(K.mul(q,d))+4*h*u+28*g*v+7*dot(b,B)
                 for d,u,v,b in zip(D,U,V,zip(*G)))


def short_lists():
    z = [x for x in ellipsoid(H,96) if K.tr(x)==-8 and divides(x)
         and divides(sub((-8,0,0),x))]
    assert set(z)==set(orbit((-8,4,4)))
    d = [x for x in ellipsoid(H,371) if K.tr(x)==21 and size(x)==371
         and divides(x)]
    assert set(d)==set(orbit((19,-4,-8))) and all(map(positive,d))
    m = [x for x in ellipsoid(H,672) if not K.tr(x) and divides(x)
         and all(K.tr(K.mul(x,a))%56==0 for a in D)]
    assert set(map(absolute,m))==set(map(absolute,orbit((16,-12,-12))+
                                        orbit((12,-4,-8))))
    assert {size(x) for x in m}=={224,672}
    print("Cubic center: short lists",len(z),len(d),len(m))
    a = [B for B in product((-3,-1,1,3),repeat=3) if sum(B)==-3
         and all(t%56==0 for t in coefficient(d[0],0,0,B))]
    assert a==[(-1,-1,-1)]


# dlog of the action on K, using sigma(zeta)=zeta^3.
def log(a):
    return (None,0,2,1,1,2,0)[a%7]


def twiced_cos(k):
    return (2,0,0) if not k%7 else orbit(K.r)[(1+log(k))%3]


def inverse(j):
    # S T^n S vacuum coefficient, transformed over the seventh roots.
    # If A_n=sum (C_i-D_i) zeta^(in), n odd, then A_n=56 sigma_1/n(Z).
    a,b = (0,0,0),(0,0,0)
    for k in (1,2,3):
        u = twiced_cos(j*k)
        a = add(a,K.mul(u,orbit(Z)[-log(k)]))
        b = add(b,K.mul(u,orbit(Y)[(2-log(k))%3]))
    # Sum these nonconstant modes, then restore the zero coefficients
    # from j=0. Thus the inverse transforms use only division by 7.
    return scale(8,a),scale(8,b)


def moments():
    C0,D0 = (668,0,0),(420,0,0)
    a0,b0 = inverse(0)
    for j in (1,2,4):
        a,b = inverse(j)
        m = add(sub(C0,D0),sub(a,a0))
        u = add(add(C0,D0),sub(b,b0))
        z = orbit((-8,4,4))[log(j)*2%3]
        f = sub((-8,0,0),z)
        expected = add(scale(2,square(z)),square(f))
        assert add(u,m)==scale(2,expected)
        if j==1:
            assert expected==(176,16,-32) and sub(u,m)==(800,96,-192)
        assert [v for v in orbit((-8,4,4)) if
                add(scale(2,square(v)),square(sub((-8,0,0),v)))==expected]==[z]
        target = sub(u,m)
        small = orbit((12,-4,-8))
        big = orbit((16,-12,-12))
        options = [(v,) for v in big]+list(combinations_with_replacement(small,3))
        solutions = [opt for opt in options
                     if tuple(2*sum(a) for a in zip(*map(square,opt)))==target]
        assert solutions==[(big[log(j)*2%3],)]
    print("Cubic center: weights at zeta and minus zeta",
          (176,16,-32), (400,48,-96))


def positions():
    # (name, q, theta = (-1)^e * zeta^j, h, g, three eight-coordinates).
    ones = (1,)*3
    zeros = (0,)*3
    neg = (-1,)*3
    for i,q in enumerate(orbit(Z)):
        yield 'P'+str(i),q,0,0,2,0,ones
    for g in (1,-1):
        yield 'A'+str(g),(8,0,0),0,0,4,0,zeros
    for i in range(3):
        yield 'B'+str(i),(7,0,0),0,0,0,0,tuple(8*(i==j)-1 for j in range(3))
    for g in (1,-1):
        yield 'X'+str(g),K.one,0,0,-3,g,ones
    for i in range(4):
        yield 'W'+str(i),(7,0,0),0,0,0,0,neg
    for i,q in enumerate(orbit((19,-4,-8))+((7,0,0),)):
        yield 'D'+str(i),q,1,0,0,0,neg
    for i in range(3):
        z = orbit((-8,4,4))[i]
        f = sub((-8,0,0),z)
        for j in (2**i,7-2**i):
            for g in (1,-1):
                yield f'C{j}_{g}',absolute(z),0,j,1 if positive(z) else -1,g,zeros
            yield f'C{j}_0',absolute(f),0,j,2 if positive(f) else -2,0,zeros
            w = orbit((16,-12,-12))[i]
            yield f'E{j}',absolute(w),1,j,0,0,zeros


def run():
    assert (-446)**3+1000*446**2+2*10**6*446-10**9>0
    assert (-445)**3+1000*445**2+2*10**6*445-10**9<0
    short_lists()
    moments()
    L = list(positions())
    assert len(L)==42 and len(set(x[0] for x in L))==42
    for i,(name,q,e,j,h,g,b) in enumerate(L):
        assert positive(q) and divides(q)
        u = coefficient(q,h,g,b)
        assert min(u)>=0 and not any(x%56 for x in u) and u[0]==56*(i<8)
        if name=='D2':
            assert u==tuple(56*(t==4) for t in range(8))
    assert sum(size(x[1]) for x in L)==3*56**2
    print("Cubic center: 42 positive columns, D2 forgets to X4")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
