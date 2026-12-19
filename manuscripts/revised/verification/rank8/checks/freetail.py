"""Outward integer intervals in the small-reciprocal argument.

Every variable, including the error parameter, ranges over closed
intervals. A box may be dropped only on a strict contradiction or
on proving the stated conclusion throughout the box. The assertions
stop the check on every undecided leaf.
"""
from math import isqrt, gcd
from itertools import permutations
from freedescent import fields

S=10**9
E=S//10**8
M=S//1000


class I:
    __slots__='lo','hi'

    def __init__(self,a,b=None):
        self.lo,self.hi=a,a if b is None else b
        assert self.lo<=self.hi

    def __repr__(self):
        return '[%s,%s]'%(self.lo,self.hi)

    def __add__(self,y):
        if isinstance(y,int):return I(self.lo+y*S,self.hi+y*S)
        return I(self.lo+y.lo,self.hi+y.hi)

    __radd__=__add__

    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y

    def __mul__(self,y):
        if isinstance(y,int):
            return I(self.lo*y,self.hi*y) if y>=0 else -self*(-y)
        v=(self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        return I(min(v)//S,-(-max(v)//S))

    __rmul__=__mul__

    def __truediv__(self,y):
        assert y.lo>0
        return self*I(S*S//y.hi,-(-S*S//y.lo))

    def norm2(self):
        return I((min(self.lo**2,self.hi**2)//S if self.lo*self.hi>0 else 0),
                 -(-max(self.lo**2,self.hi**2)//S))

    def sqrt(self):
        return I(isqrt(self.lo*S),isqrt(self.hi*S)+1)

    def contains(self,a,b):
        return a*M<=self.lo and self.hi<=b*M

    def halves(self):
        m=(self.lo+self.hi)//2
        assert self.lo<m<self.hi
        return I(self.lo,m),I(m,self.hi)


unit=I(0,S)
tiny=I(0,E)
short=I(0,S//2000)


def possible(d,q2,p2,h=0):
    # q2,p2 enclose the squared moduli. h/4 is a lower bound
    # for the squared modulus on a full negative list.
    w=d*p2.lo
    v=d*q2.lo
    return (w<=4*gcd(d,2)*S and v<=4*gcd(d,4)*S
            and (8*S-w)**2>=4*v*S and
            4*v+8*w+d*h*S<=64*S)


def near(x):
    return (2*x-1+I(-4*E,4*E)).norm2()


def test(ds,L,x,s,r,answers):
    # Involution exchanging 0,2 and 1,3. Small positions 0 and 1.
    a,d,c=ds
    cyclic=d==0
    q0=r*tiny
    q1=x-q0
    q3=1-x-tiny
    y=q3/q1
    z=(L-r*(1-s)-y*s-(tiny-r*q0)*unit)/(q1/q3-r)
    t=1-s-z-q0*unit
    if min(t.hi,z.hi)<0 or z.hi<q3.lo or s.lo>q1.hi:return
    if min(t.lo,z.lo)>S:return
    if cyclic:
        # ds=(8,0,b). A negative list in the b=16 case
        # contributes at least 1/4 to the faithful cost.
        if not possible(a,near(tiny),near(t)):return
        P=(t-q0*unit).norm2()+(s-z).norm2()
        if not possible(c,near(x),P,int(c==16)):return
    else:
        if (not possible(d,near(tiny),near(t)) or
            not possible(a,near(x),near(s)) or
            not possible(c,near(x),near(z))):return
    B=(q1+q3)*s*z/(q1*q3)
    H=B+(1+r)*t*(s/q1)*unit
    low=max(1,-(-H.lo//S))
    high=min(L-1,H.hi//S)
    if low>high:return
    if r is short and low==high==1:
        if cyclic and L==2 and c==16:
            answers.add((ds,L))
            return
        if ds==(12,8,24) and L==2 and x.lo>800*M and t.hi<325*M:
            answers.add((ds,L))
            return
        if (ds==(12,8,24) and L==3 and x.lo>845*M and
            t.hi<324*M and s.hi<263*M):
            answers.add((ds,L))
            return
        if ds==(8,12,24) and L==4 and x.lo>890*M and t.hi<361*M:
            answers.add((ds,L))
            return
        if (ds==(5,8,40) and L==2 and x.contains(805,808) and
            s.contains(305,312) and t.contains(227,234) and z.contains(458,466)):
            answers.add((ds,L))
            return
    assert max(x.hi-x.lo,s.hi-s.lo)>5,(ds,L,x,s,r,t,z,low,high)
    if 3*(x.hi-x.lo)>=s.hi-s.lo:
        for u in x.halves():test(ds,L,u,s,r,answers)
    else:
        for u in s.halves():test(ds,L,x,u,r,answers)


def adjacent(b,x,s,t):
    # Small positions 0 and 2. The tiny coordinate is 1.
    # x=q0+q2, s=p2, t=p1, z=p3, 0<=r=q0/q1<=1.
    z=1-s-t-tiny
    if z.hi<(1-x-tiny).lo:return
    Q=(x+I(-2*E,2*E)).norm2()+(1-x+I(-2*E,2*E)).norm2()
    P=(s-tiny).norm2()+(t-z).norm2()
    if not possible(b,Q,P,int(b==16)):return
    a=s/(x-tiny)
    f=z/(1-x-tiny)
    L=unit*t+tiny*a+(x-tiny)*f+(1-x-tiny)*unit*a
    H=unit*t*a+t*a+s*f+z*unit*a
    if max(1,-(-H.lo//S))>min(H.hi//S,L.hi//S-1):return
    if max(2,-(-L.lo//S))>L.hi//S:return
    assert max(x.hi-x.lo,s.hi-s.lo,t.hi-t.lo)>20,(b,x,s,t,z,L,H)
    V=(x,s,t)
    i=max(range(3),key=lambda i:(V[i].hi-V[i].lo)*(3 if i==0 else 1))
    for u in V[i].halves():
        adjacent(b,*(V[:i]+(u,)+V[i+1:]))


def ratio_equal(c):
    for a in range(3,18):
        if isqrt(c*(a*a-4))**2!=c*(a*a-4):continue
        m=(I((a*a-4)*S)).sqrt()
        R=(a-m)*I(S//2)
        X=I(S)/(1+R)+I(-E,E)
        if X.lo>910*M:continue
        yield X,R


def run():
    out=set()
    for K in fields():
        a,b,c=K.ds
        if b==c:
            if a==8:
                for L in range(2,20):
                    test((8,0,b),L,I(618*M,(935 if b==16 else 800)*M),unit,short,out)
            if b in (16,20):
                adjacent(b,I(618*M,(855 if b==16 else 889)*M),unit,unit)
            continue
        for ds in permutations(K.ds):
            if ds[1] not in (8,12):continue
            for L in range(2,20):
                test(ds,L,I(618*M,910*M),unit,short,out)
                for x,r in ratio_equal(ds[2]):
                    test(ds,L,x,unit,r,out)
    print("Small reciprocals, possible indices and L",sorted(out))


if __name__=='__main__':
    run()
