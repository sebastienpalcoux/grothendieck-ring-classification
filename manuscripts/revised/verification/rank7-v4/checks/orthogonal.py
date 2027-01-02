"""Closed-interval test for the two quartic frames.

All endpoints are integers in units of 10^-16. Division is only used
for positive denominators and is rounded outwards.
"""
from itertools import combinations, permutations
from math import isqrt
from collections import Counter
from functools import lru_cache

from common import Q
from quartic import (I, TAIL, S, Q2, TYPES, WMAX, SMALL, dot, projection, det)

SCALE = 10**16

class Box:
    __slots__=('l','h')

    def __init__(self,l,h):
        self.l,self.h=l,h

    def __add__(x,y):
        if type(y)==int:
            return Box(x.l+y*SCALE,x.h+y*SCALE)
        return Box(x.l+y.l,x.h+y.h)

    __radd__=__add__

    def __sub__(x,y):
        if type(y)==int:
            return Box(x.l-y*SCALE,x.h-y*SCALE)
        return Box(x.l-y.h,x.h-y.l)

    def __rsub__(x,y):
        return Box(y*SCALE-x.h,y*SCALE-x.l)

    def __neg__(x):
        return Box(-x.h,-x.l)

    def __mul__(x,y):
        if type(y)==int:
            return Box(x.l*y,x.h*y) if y>=0 else Box(x.h*y,x.l*y)
        a=x.l*y.l; b=x.h*y.l; c=x.l*y.h; d=x.h*y.h
        return Box(min(a,b,c,d)//SCALE,-(-max(a,b,c,d)//SCALE))

    __rmul__=__mul__

    def __truediv__(x,y):
        if type(y)==int:
            assert y>0
            return Box(x.l//y,-(-x.h//y))
        assert y.l>0
        return Box(x.l*SCALE//(y.l if x.l<0 else y.h),
                   -(-x.h*SCALE//(y.h if x.h<0 else y.l)))

    def sq(x):
        a,b=x.l*x.l,x.h*x.h
        return Box(0 if x.l<=0<=x.h else min(a,b)//SCALE,-(-max(a,b)//SCALE))

    def root(x):
        assert x.h>=0
        return Box(isqrt(max(0,x.l)*SCALE),1+isqrt(x.h*SCALE))

    def cap(x,y):
        l=max(x.l,y.l)
        h=min(x.h,y.h)
        if l<=h:
            return Box(l,h)

    def __str__(x):
        return '[%f,%f]'%(x.l/SCALE,x.h/SCALE)

    __repr__=__str__


def box(a,b=None):
    if b is None:
        b=a
    return Box(int(a*SCALE//1),-int(-b*SCALE//1))


def hull(opts):
    return Box(min(x.l for x in opts),max(x.h for x in opts)) if opts else None


def pad(a):
    return box(-a,a)


ONE=box(1)
ZERO=box(0)
s=box(S)
q=box(Q2)
W=box(WMAX)
# Bounds on x,z,u,v and the individual nonphysical p,y pairs.
X=box(Q(167,1000),Q(198,1000))
Z=box(Q(49,1000),Q(149,1000))
U=box(Q(-8,1000),Q(72,1000))
V=box(Q(-37,1000),Q(37,1000))
PB=((s-X+Z)/2,X,(s-X-Z)/2)
YB=((q-U+V)/2,U,(q-U-V)/2)
ASSIGN=list(permutations(range(3)))
TRI=list(combinations(TAIL,3))
PAIRS=list(combinations(TAIL,2))
ROT=Q(2,10**11)
# Coordinate perturbation at most 2*10^-11 in a selected bad position.
assert SMALL+Q(1,10**22)<ROT
# Error for projecting a single row into one or two exact kernels.
SING=pad(Q(1,10**8))
PAIR=pad(Q(1,10**7))
assert 4*ROT**2*80*13*100 < Q(2,10**8)**2
assert 100*ROT**2 < Q(1,10**9)**2


def forms(m):
    if m:
        return ((0,0,0),(0,2,1),(2,0,0),(2,2,0),(0,2,0),(2,2,-1),(0,0,2))
    return ((0,0,0),(0,2,1),(2,0,1),(2,0,0),(0,2,0),(2,2,0),(0,0,2))


def linear(coeff,u):
    return (u[0]*coeff[0]+u[1]*coeff[1]+u[2]*coeff[2])/2


def blade(t,i,k):
    # Contraction of the Hodge dual of the three static rows, divided by two.
    def entry(a,b):
        sub=(i,k,a,b)
        if len(set(sub))<4:
            return 0
        rest=tuple(j for j in I if j not in sub)
        order=sub+rest
        parity=sum(x>y for r,x in enumerate(order) for y in order[r+1:])%2
        c=det([[r[x] for x in rest] for r in t])
        assert not c%2
        return (-1)**parity*(c//2)
    return [[entry(a,b) for b in I] for a in I]


def make_data(m):
    t=TYPES[m]
    P=projection(t)
    # Coordinate 7 denotes the all-ones vector, not a simple.
    P=[r+[sum(r)] for r in P]
    P.append([sum(v) for v in zip(*P)])
    F=forms(m)
    for r in t:
        assert all(dot(r,v)==0 for v in zip(*F))
    bs={}
    for i,k in PAIRS:
        J=blade(t,i,k)
        bs[i,k]=tuple(tuple(dot(r,v) for v in zip(*F)) for r in J)
    return F,bs,[[box(x) for x in r] for r in P]


def bad_bound(G,x,z,u,v,planes):
    # True means impossible: a lower bound on 4W from the rotation
    # inequalities exceeds its upper bound from the least dimension.
    x=x.cap(X);z=z.cap(Z);u=u.cap(U);v=v.cap(V)
    if not all((x,z,u,v)):
        return True
    a=(x,z,u,v)
    alpha,beta=planes
    lo=max((sum(c*t for c,t in zip(row,a))-value).l for row,value in alpha)
    # Each bound is necessary. Using one representative of an angle
    # family is sufficient for soundness.
    for row,value in beta:
        if (sum(c*t for c,t in zip(row,a))-value).l + lo > G:
            return True
    return False


def possible3(Ps,Ys,G,planes):
    # Ps[r],Ys[r] are the respective intervals for the three rows.
    for j,k,l in ASSIGN:
        p0=Ps[j].cap(PB[0]);p1=Ps[k].cap(PB[1]);p2=Ps[l].cap(PB[2])
        if not p0 or not p1 or not p2:
            continue
        y0=Ys[j].cap(YB[0]);y1=Ys[k].cap(YB[1]);y2=Ys[l].cap(YB[2])
        if not y0 or not y1 or not y2:
            continue
        x=p1.cap(s-p0-p2);u=y1.cap(q-y0-y2)
        if not x or not u:
            continue
        z=(p0-p2).cap(Z)
        v=(y0-y2).cap(V)
        if z and v and not bad_bound(G,x,z,u,v,planes):
            return True
    return False


def compatible(p,y):
    return any(p.cap(a) and y.cap(b) for a,b in zip(PB,YB))


def test_pair(u,i,k,cols,data,gram,G,planes):
    F,bs,P=data
    b=[linear(row,u) for row in bs[i,k]]
    N=sum(x.sq() for x in b)
    if N.l<SCALE//100:
        return cols
    bsum=sum(b)
    p=b[0].sq()/N+PAIR
    y=b[0]*bsum/N+PAIR
    if not compatible(p,y):
        return ()
    keep=[]
    for h in cols:
        if (b[h].sq()/N).l<=PAIR.h:
            keep.append(h)
            continue
        # C is the Gram matrix of the two rows left over. One of
        # them has a very small h coordinate, so the other has
        # p=C_0h^2/C_hh and y=C_0h*C_nu,h/C_hh up to small errors.
        A=gram(0,h)-b[0]*b[h]/N+PAIR
        B=gram(7,h)-bsum*b[h]/N+PAIR
        D=gram(h,h)-b[h].sq()/N+PAIR
        if D.l<=0:
            keep.append(h)
            continue
        z=A.sq()/D
        w=A*B/D
        if possible3((p,z,s-p-z),(y,w,q-y-w),G,planes):
            keep.append(h)
    return tuple(keep)


def test_single(i,k,l,gram):
    # r is the row with small i entry. After normalization in the
    # plane H, r_k r_l is known up to the stated error. Restrict both
    # p and y using double angles in this plane.
    c=gram(i,i)
    if c.l<SCALE//100:
        return (box(0,1),box(-3,3))
    def H(x,y):
        return gram(x,y)-gram(i,x)*gram(i,y)/c
    K=H(k,k)*H(l,l)
    hkl=H(k,l)
    w=2*gram(k,l)-hkl+SING
    D=K-w.sq()
    if D.h<0:
        return
    if K.l<=0:
        return (box(0,1),box(-3,3))
    h00=H(0,0)
    def bounds(a):
        h0a=H(0,a)
        r=H(0,k)*H(a,l)+H(0,l)*H(a,k)-h0a*hkl
        E=h00*H(a,a)*K-r.sq()
        if E.h<0:
            return
        s=(D*E).root()
        p=h0a*K+r*w
        return ((p-s)/(2*K)+SING,(p+s)/(2*K)+SING)
    p=bounds(0)
    if not p:
        return
    y=bounds(7)
    if not y:
        return
    pairs=[]
    for a,b in zip(PB,YB):
        for x in p:
            if not (z:=x.cap(a)):
                continue
            for t in y:
                if t.cap(b):
                    pairs.append((z,t.cap(b)))
    if pairs:
        return tuple(hull(L) for L in zip(*pairs))


def test_distinct(ix,gram,G,planes):
    p,y=[],[]
    for j,i in enumerate(ix):
        r=test_single(i,ix[j-1],ix[j-2],gram)
        if not r:
            return False
        p.append(r[0])
        y.append(r[1])
    return possible3(p,y,G,planes)


def visit(u,pairs,singles,data,planes,ct,depth=0,limit=40):
    ct['cells']+=1
    ct['depth']=max(ct['depth'],depth)
    F,bs,P=data
    a=[linear(v,u) for v in F]
    g=sum(x.sq() for x in a)
    if g.l>1263*SCALE//100:
        return
    a.append(sum(a))
    G=(4*(ONE/g+box(Q(2,10**5)+Q(1,10**9)))).h
    @lru_cache(None)
    def gram(i,j):
        return P[i][j]-a[i]*a[j]/g
    rem=[]
    for i,k,cols in pairs:
        t=test_pair(u,i,k,cols,data,gram,G,planes)
        if t:
            rem.append((i,k,t))
    ss=[w for w in singles if test_distinct(w,gram,G,planes)]
    gram.cache_clear()
    if rem or ss:
        if depth==limit:
            print('undecided',u,rem,ss,ct,flush=True)
            raise AssertionError
        i=max(range(3),key=lambda j:u[j].h-u[j].l)
        m=(u[i].l+u[i].h)//2
        assert u[i].l<m<u[i].h
        for x in (Box(u[i].l,m),Box(m,u[i].h)):
            visit(u[:i]+(x,)+u[i+1:],rem,ss,data,planes,ct,depth+1,limit)


def geometry(price_rows):
    rr=[(tuple(map(box,r[:4])),box(b)) for r,b in price_rows]
    planes=rr[:4],rr[4:]
    pp=[(i,k,tuple(h for h in TAIL if h not in (i,k))) for i,k in PAIRS]
    for m in range(2):
        data=make_data(m)
        cnt=Counter()
        for j in range(3):
            init=[box(1,Q(5,4)),box(1,Q(5,4)),box(1,Q(3,2))]
            init[j]=ONE
            visit(tuple(init),pp,TRI,data,planes,cnt)
            print(m,j,dict(cnt),flush=True)
        assert (cnt["cells"],cnt["depth"])==((60927,27),(155601,23))[m]


if __name__=='__main__':
    from quartic import boxes
    geometry(boxes())
