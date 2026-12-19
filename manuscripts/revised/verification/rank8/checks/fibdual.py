"""The quartic Fibonacci case with a non-self-dual pair.
Arithmetic in the basis 1,phi, as in fibquad. All tests are exact.
"""
from itertools import product
from math import isqrt
from functools import cache
from fibquad import (Q,ZERO,ONE,N,ROOT,add,scale,mul,div,norm,conj,pos,
                     integral,shapes,full)
from integral import divisors


def neg(x):
    return scale(x,-1)


def sub(x,y):
    return add(x,neg(y))


def sq(x):
    return mul(x,x)


def mag(x):
    return x if pos(x) else neg(x)


def inside(x):
    return not pos(neg(x)) and not pos(sub(x,ONE))


def labels():
    # u up to both signs, s up to sign.  The complex row requires
    # s=1+u mod 2.  An even L is consequently divisible by four.
    sqr={sq(z):z for z in shapes((5300,0))+(ZERO,)}
    even=[(u,scale(t,2)) for t,u in sqr.items() if u[0]%2 and not u[1]%2]
    assert pos(sub(full((16,1)),(2000,0)))
    for k in range(-1,16):
        for m in range(1,2001):
            L=full((k,m))
            if not pos(sub((2000,0),L)):
                break
            h=sub(L,(2,0))
            if not pos(h) or not pos(conj(h)):
                continue
            if m%2:
                u=sub(div(L,conj(L)),ONE)
                assert integral(u)
                u=tuple(map(int,u))
                options=[(u,scale(sq(u),2))]
            elif m%4==0:
                options=even
            else:
                continue
            for u,t in options:
                s=sqr.get(sub(h,t))
                if s is None:
                    continue
                if not integral(scale(add(ONE,u,s),Q(1,2))):
                    continue
                if ZERO in (s,u) and abs(norm(add(s,u)))!=1:
                    continue
                yield L,u,s
                if not m%2:
                    yield L,neg(u),s


alpha=div(ONE,N)
beta=conj(alpha)


def keep(L,u,s):
    a=sub(ONE,div((2,0),L))
    b=sub(ONE,div(scale(add(ONE,u),2),L))
    v,w=mul(alpha,a),mul(beta,b)
    t,y=add(v,conj(v)),add(w,conj(w))
    return (inside(mul(ROOT,sub(conj(v),v))) and
            inside(mul(ROOT,sub(w,conj(w)))) and
            inside(y) and not pos(sub(mag(sub(scale(t,2),ONE)),y)))


def cap(L,u,s,alpha,beta):
    # First j in [1,1000] excluding abs(z)>=j/100.
    a=sub(L,(2,0))
    b=mag(sub(a,scale(u,2)))
    g=add(mul(alpha,a),mul(beta,b))
    b=scale(mul(beta,mag(s)),200)

    def fails(j):
        x=sub(scale(g,j),b)
        return pos(x) and pos(sub(scale(sq(x),10**6),
                            scale(mul(L,add((40000,0),scale(L,j*j))),517**2)))
    if not fails(1000):
        return None
    l,h=0,1000
    while l+1<h:
        m=(l+h)//2
        if fails(m):
            h=m
        else:
            l=m
    return h


def last():
    L,u,s=(112,176),(3,6),(2,4)
    h=sub(L,(2,0))
    a=25*norm(add(sq(s),(2,0)))**2
    b=25*norm(add(sq(u),ONE))**2
    count=0
    for r,l in product(divisors(a),divisors(b)):
        for m,n in product((r,-r),(l,-l)):
            t=4*n-m-1
            D=t*t-4*m
            if D<0 or D%5 or isqrt(D//5)**2!=D//5:
                continue
            for j in {isqrt(D//5),-isqrt(D//5)}:
                if (t-j)%2:
                    continue
                x=(t-j)//2,j
                count+=1
                z=div(sub(add(mul(sq(h),x),mul(L,sq(s))),scale(sq(u),4)),
                      scale(mul(mul(L,u),s),2))
                assert not integral(z)
    print('Relative norm divisors',a,b,'norm elements',count)


def run():
    R=[r for r in labels() if keep(*r)]
    assert len(set(R))==len(R)
    left=[]
    special=[]
    trials=0
    for L,u,s in R:
        if ZERO in (s,u):
            special.append((L,u,s))
            if L==(3,0) or u==ONE:
                continue
        h=sub(L,(2,0))
        if ZERO not in (s,u):
            assert norm(h)>4
        f=cap(L,u,s,alpha,beta)
        g=cap(conj(L),conj(u),conj(s),beta,alpha)
        if f is None or g is None:
            assert (L,u,s)==((112,176),(3,6),(2,4))
            continue
        if f*g<=10000:
            continue
        left.append((L,u,s,f,g))
        for z in shapes((101,0)):
            if not pos(sub((f,0),scale(z,100))):
                continue
            if not pos(sub((g,0),scale(mag(conj(z)),100))):
                continue
            trials+=1
            assert not integral(div(add((4,0),mul(L,sq(z))),sq(h)))
    print('Fibonacci dual, relative labels',len(R),'axes',sorted(special))
    print('Nonzero z tests',trials,'boxes',sorted(left))
    last()


if __name__=='__main__':
    run()
