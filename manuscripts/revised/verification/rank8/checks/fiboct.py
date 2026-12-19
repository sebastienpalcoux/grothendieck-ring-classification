"""Degree eight with Fibonacci.  No table of rings is used.

The profile generator and outward-rounded Fourier bounds come from
octic.py.  Check two compressed operators by exact group algebra in
Z[zeta_5] [SL_2(F_5)].  Bound a conditional moment by convexity on
three small polytopes, with integer coordinates rounded out by an
explicit common tolerance.
"""
from itertools import product, combinations
from fractions import Fraction as Q
from math import isqrt, prod
from functools import cache

import octic as oc


def profiles():
    R=oc.R
    keep=[]
    count=0
    for n,ds,H,k in oc.fields():
        if k is not None:
            assert prod(d for d,t in ds)*k*k < 2**100
            continue
        if (5,4) not in ds:
            continue
        count+=1
        for b,c in ((0,1),(1,2),(1,1),(2,1)):
            # b(1-1/sqrt5)+c(1+1/sqrt5)
            lower=(b+c)*R+(c-b)*(oc.rootinv(5)-(c>b))
            upper=sum(oc.loss(d%2==0,t,R,1,0,b,c,True)*oc.rootinv(d)
                      for d,t in ds if d!=5)
            if upper<(lower-R//1000)*R:
                break
        else:
            keep.append((n,tuple(d for d,t in ds)))
            assert max(sum(z*oc.rootinv(d) for z,(d,t) in zip(row,ds))
                       for row in oc.subsets(n,2)) < 1941*R*R//1000
    assert keep==[(4,(12,15,20,5,60,15,20))]
    print('Octic Fibonacci profiles, remaining',count,keep)


# Cyclotomic integers in the basis 1,z,z^2,z^3.
def zn(n):
    out=[0]*5
    out[n%5]=1
    return tuple(x-out[4] for x in out[:4])


def add(*values):
    return tuple(map(sum,zip(*values)))


def times(n,x):
    return tuple(n*v for v in x)


@cache
def mul(a,b):
    c=[0]*5
    for i,s in enumerate(a):
        for j,t in enumerate(b):
            c[(i+j)%5]+=s*t
    return tuple(x-c[4] for x in c[:4])


O=(0,0,0,0)
I=zn(0)
R=add(zn(1),times(-1,zn(-1)))   # i sqrt(n)
PH=add(I,zn(1),zn(-1))
ROOT=add(times(2,PH),times(-1,I))
A=add(times(5,I),times(-1,ROOT))  # 10/n
B=add(times(10,I),times(-1,A))
F=mul(R,A)                       # 10 S_F[0,0]
V=mul(times(-1,A),add(zn(-2),mul(mul(PH,PH),zn(2))))  # 10 V_F[0,0]
ID=(1,0,0,1)
S=(0,4,1,0)
T=(1,1,0,1)
D=(2,0,0,3)


@cache
def group(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e+b*g)%5,(a*f+b*h)%5,(c*e+d*g)%5,(c*f+d*h)%5


def fib_rep():
    # Matrices in the queue are scaled by 10.
    fs=(F,mul(PH,F),mul(PH,F),times(-1,F))
    ft=(times(10,zn(-1)),O,O,times(10,zn(1)))
    ten=times(10,I)
    images={ID:(ten,O,O,ten)}
    todo=[ID]
    while todo:
        g=todo.pop()
        v=images[g]
        for t,w in ((S,fs),(T,ft)):
            x=group(g,t)
            r=[]
            for i,j in product(range(2),repeat=2):
                a=add(mul(v[2*i],w[j]),mul(v[2*i+1],w[2+j]))
                assert all(b%10==0 for b in a)
                r.append(tuple(b//10 for b in a))
            if x not in images:
                todo.append(x)
                images[x]=tuple(r)
            assert images[x]==tuple(r)
    assert len(images)==120
    assert images[D][0]==O
    assert images[group(S,S)][0]==times(-10,I)
    u=group(S,group(group(T,T),S))
    assert images[u][0]==V
    return images,u


def ga(x,y):
    z={}
    for g,a in x.items():
        for h,b in y.items():
            k=group(g,h)
            z[k]=add(z.get(k,O),mul(a,b))
    return {k:v for k,v in z.items() if v!=O}


def shift(x,c,y):
    return {k:z for k in x.keys()|y.keys()
            if (z:=add(x.get(k,O),mul(c,y.get(k,O))))!=O}


def compressed():
    images,u=fib_rep()
    for sign in (1,-1):
        # p=10P, S_0,V_0 and their products with D scaled by 1000.
        p={}
        t=ID
        for k in range(5):
            p[t]=zn(-k)
            p[group(t,group(S,S))]=times(-sign,zn(-k))
            t=group(t,T)
        def op(x):
            return ga(p,ga({x:images[x][0]},p))
        s=op(S)
        w=op(group(S,D))
        assert op(u)==w
        assert not shift(op(group(u,D)),times(-sign,I),s)
        # Joint real or purely imaginary roots, both scaled by 100.
        if sign==1:
            roots=[(times(10,A),times(10,B)),
                   (times(-20,PH),times(20,add(PH,times(-1,I))))]
            roots.append(roots[-1][::-1])
        else:
            a=times(20,R)
            b=mul(a,add(PH,times(-1,I)))
            c=mul(R,add(times(20,I),times(-8,ROOT)))
            d=mul(R,add(times(-10,I),times(-6,ROOT)))
            roots=[(times(-1,a),b),(b,a),(c,d)]
        for i,(x,y) in enumerate(roots):
            h=p
            for j,(r,t) in enumerate(roots):
                if j!=i:
                    h=ga(h,shift(s,times(-1,r),p))
            assert not ga(h,shift(s,times(-1,x),p))
            assert not ga(h,shift(w,times(-1,y),p))
        print('Local five, sign',sign,'joint root pairs',len(roots))


# The slopes used in the convex bound are algebraic. Use intervals of
# rationals and certify each displayed integer to within 1/L.
L=10**7


class Interval:
    def __init__(self,a,b=None):
        self.a=Q(a)
        self.b=self.a if b is None else Q(b)
        assert self.a<=self.b

    def __neg__(self):
        return Interval(-self.b,-self.a)

    def __add__(self,x):
        v=box(x)
        return Interval(self.a+v.a,self.b+v.b)

    __radd__=__add__

    def __mul__(self,x):
        v=box(x)
        a=[i*j for i,j in product((self.a,self.b),(v.a,v.b))]
        return Interval(min(a),max(a))

    __rmul__=__mul__

    def inv(self):
        assert self.a>0
        return Interval(1/self.b,1/self.a)

    def sqrt(self):
        n=10**18
        l,h=self.a*n*n,self.b*n*n
        return Interval(Q(isqrt(l.numerator//l.denominator),n),
                        Q(1+isqrt(h.numerator//h.denominator),n))

    def rounded(self):
        a=round(self.a*L)
        assert a-1<self.a*L<=self.b*L<a+1
        return a


def box(x):
    return x if isinstance(x,Interval) else Interval(x)


def polytopes():
    r=box(5).sqrt()
    phi=(1+r)*Q(1,2)
    n=2+phi
    a=n.inv()
    b=1+-a
    real=[(a,b),(-phi*Q(1,5),(phi+-1)*Q(1,5)),
          ((phi+-1)*Q(1,5),-phi*Q(1,5))]
    c=n.sqrt()*Q(1,5)
    imag=[(-c,c*(phi+-1)),(c*(phi+-1),c),
          (c*(1+(-2)*r.inv()),c*Q(-1,2)*(1+3*r.inv()))]
    out=[]
    for d,roots,s in ((12,real,1),(3,imag,-1),(4,imag,-1)):
        poly=[]
        local=[(1,-1),(Q(-1,2),-1),(0,1)] if d==3 else [(1,0),(0,2)]
        for (x,y),(j,k),sg in product(roots,local,(-1,1)):
            t=sg*box(d).sqrt().inv()
            poly.append(tuple(z.rounded() for z in (t*j*x,t*j*y,t*k*y,t*k*s*x)))
        out.append(poly)
    return (a.rounded(),b.rounded()),out


SIGNS=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]


def vertices(a,b,polys):
    # Three independent convex combinations, with two bands on the sum.
    # A basic solution has at most five terms.  Choose a base term in
    # each polytope, then zero, one or two more terms.
    for counts in product((1,2,3),repeat=3):
        t=sum(counts)-3
        if t>2:
            continue
        pool=[list(combinations(v,k)) for v,k in zip(polys,counts)]
        for point in product(*pool):
            X=a+point[0][0][0]+point[1][0][0]+point[2][0][0]
            Y=b+point[0][0][2]+point[1][0][2]+point[2][0][2]
            diff=[(w[0]-v[0][0],w[2]-v[0][2]) for v in point for w in v[1:]]
            if t==0:
                if abs(X)<=5 and abs(Y)<=5:
                    yield point,1,()
            elif t==1:
                (f,g),=diff
                for x,y,h,j in ((X,Y,f,g),(Y,X,g,f)):
                    if h==0:
                        continue
                    for z in (-5,5):
                        m=z-x
                        if 0<=m*h<=h*h and abs(y*h+j*m)<=5*abs(h):
                            yield point,h,(m,)
            else:
                (f,g),(h,j)=diff
                det=f*j-g*h
                if det==0:
                    continue
                for e,u in ((-5,-5),(-5,5),(5,-5),(5,5)):
                    m=(e-X)*j-(u-Y)*h
                    if not 0<=m*det<=det*det:
                        continue
                    l=f*(u-Y)-g*(e-X)
                    if not 0<=l*det<=det*det:
                        continue
                    if 3 in counts and abs(m+l)>abs(det):
                        continue
                    yield point,det,(m,l)


def moment():
    (a,b),polys=polytopes()
    maxval=Q(0)
    minp=Q(1)
    counts=[0,0,0]
    for point,den,nums in vertices(a,b,polys):
        counts[len(nums)]+=1
        it=iter(nums)
        p=[]
        y=[]
        for v in point:
            w=[next(it) for _ in v[1:]]
            w=[den-sum(w)]+w
            p.append(sum(z*i[1] for z,i in zip(w,v)))
            y.append(sum(z*i[3] for z,i in zip(w,v)))
        value=0
        for signs in SIGNS:
            P=Q(b*den+sum(i*j for i,j in zip(signs,p)),4*L*den)-Q(1,L)
            Y=abs(Q(a*den+sum(i*j for i,j in zip(signs,y)),4*L*den))+Q(1,L)
            assert P>Q(11,100)
            minp=min(minp,P)
            value+=Y**2/P
        maxval=max(maxval,value)
    assert counts[2]>0 and maxval<Q(33,100)
    print('Fibonacci conditional moment, vertices',counts,
          'min p >',int(minp*10**6),'/ 10^6, sum <',1+int(maxval*10**6),'/ 10^6')


def run():
    profiles()
    compressed()
    moment()


if __name__=='__main__':
    run()
