"""Descent for a commutative free involution in degree four.

The two uses of the integral rays are independent. First bound the
negative signed list when a positive reciprocal is very small. Then
compare the signed and ordinary positive lists in the bounded range.
"""
from itertools import product
from math import gcd
from collections import Counter
from freefour import (Field, Q, projection, conductors, root, trace_one, match,
                      basis, rays, fourier_num, ONE, plus, scale)


def fields():
    for ds in conductors():
        a,b,c=ds
        if b==c:
            y=projection(b,1,4)
            x=Q(1,2)+y
            f=Q(1,2)-projection(b,2,2)
            if f>x-(1-x)/x and Q(618,1000)>2*y+2*root(Q(4,a*b*b),3):
                continue
        else:
            x=Q(1,2)+min(projection(d,1,4) for d in ds)
            f=Q(1,2)-max(projection(d,1,2) for d in ds)
            if x<Q(618,1000) or x-(1-x)/x<f:
                continue
        yield Field(ds)
        if ds==(40,80,80):
            yield Field(ds,True)


def compare(K,count):
    count['cyclic' if K.cyclic else 'biquadratic']+=1
    signed=[]
    for w,n in rays(K,10**96,10**8,10**8):
        count['signed rays']+=1
        E=trace_one(K,w,n,10**96)
        if not E:continue
        if any(d*x>4*gcd(d,4) for d,x in zip(K.ds,E.squares)):continue
        if any(x*10**6<236**2 for x in E.squares[int(K.cyclic):]):continue
        count['signed']+=1
        signed.append(E)
    if not signed:return

    m=max(E.n for E in signed)
    # Every conjugate is greater than one. Use only the norm bound.
    for w,n in rays(K,m,m,m):
        count['ordinary rays']+=1
        if len(set(K.orbit(w)))<4:continue
        D=trace_one(K,w,n,m)
        if not D:continue
        if any(d*x>4*gcd(d,2) for d,x in zip(K.ds,D.squares)):continue
        count['ordinary']+=1
        for E in signed:
            if E.w==D.w:continue
            assert not match(D,E),(K.ds,D.w,E.w)


def bounded():
    count=Counter()
    for K in fields():
        compare(K,count)
    print("Descent, bounded positive lists",sorted(count.items()))




# Lower bounds on |qhat|, |phat|, |qhat/2+yhat|, in thousandths.
K24=(((999,590,590),(340,0,0),(490,0,0)),
     ((590,999,590),(0,275,0),(0,490,0)))
K40=(((600,999,600),(360,510,60),(260,490,260)),)
ADJ=((0,706,706),(0,0,0),(0,350,350))
OPP=((999,230,230),(0,220,220),(490,0,0))


def profiles(ds):
    if ds==(8,12,24):return K24
    if ds==(5,8,40):return K40
    if ds[1]==ds[2] and ds[0]==8:
        return (OPP,ADJ) if ds[1]==16 else (OPP,)
    return ()


def negative(K,cnt,keep):
    ds=K.ds
    tests=profiles(ds)
    if not tests:return
    cnt['fields']+=1
    for _,p,z in tests:
        assert sum(root(Q(4,d)-Q(2*b*b+a*a,2*10**6))
                   for d,a,b in zip(ds,p,z))<Q(1461,1000)

    for w,n in rays(K,10**11,100,100):
        cnt['rays']+=1
        H=trace_one(K,w,n,10**11)
        if not H or len(set(K.orbit(H.w)))!=4:continue
        if any(x*d>4*gcd(d,4) for x,d in zip(H.squares,ds)):continue
        cnt['H']+=1
        for B,C in basis(H,True):
            cnt['bases']+=1
            a,b,c,d,r,f,g,h,i,j=C
            for e in product((-1,0,1),repeat=3):
                if any(x%2 and not s for x,s in zip((a|d|f,b|g|i,c|h|j),e)):continue
                u=ONE
                for x,s in zip(B,e):u=plus(u,scale(x,s))
                y=K.mul(H.adj,u)
                Y=tuple(Q(a,32*H.n**2) for a in fourier_num(K,y))
                Z=tuple(Q(a,128*H.n**2) for a in fourier_num(K,plus(H.adj,scale(y,2))))
                def joint(d,j,k):
                    if d%2:return d*k<=1
                    v=Q(4,d)-j/4-k
                    return v>=0 and v*v>=j*k
                if not all(joint(d,j,k) for d,j,k in zip(ds,H.squares,Y)):continue
                for t,(q,p,z) in enumerate(tests):
                    def ok(d,hh,yy,zz,l,m,v):
                        if d*(hh+Q(l*l,10**6))>4*gcd(d,4):return False
                        if d*(zz+Q(2*v*v+m*m,2*10**6))>4:return False
                        return (d%2 or
                                d*(hh+4*yy+Q(l*l+2*m*m,10**6))<=16)
                    if not all(ok(*row) for row in zip(ds,H.squares,Y,Z,q,p,z)):continue
                    assert ds==(8,16,16) and H.squares[1]>=Q(1,4)
                    U=tuple(H.trace(K.mul(x,H.units[1])) for x in B)
                    assert all(a%2==0 for a in U)
                    keep.add((t,H.w,tuple(map(int,U))))


def run():
    cnt=Counter()
    keep=set()
    for K in fields():negative(K,cnt,keep)
    print("Descent, signed negative orbit",sorted(cnt.items()))
    print("Conductor 16, test, 16H and nonunit coordinates",sorted(keep))
    bounded()


if __name__=='__main__':
    run()
