"""Three bounded positions besides the positive dimension pair.
Only rational arithmetic is used, including all limit tests.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product, combinations_with_replacement
from math import isqrt

from fourblocks import partitions
from golden import degree, mul, norm, conj, pos


def trace(x):
    return 2*x[0]+x[1]


def quotient(x,y):
    return tuple(Q(a,norm(y)) for a in mul(x,conj(y)))


def operators(c):
    if c % 2:
        assert c in (5,13)
        return ((0,1,1),(2,1,2),(4,1,3))
    return ((2,1,2),(2,-1,2))


@cache
def single(f):
    if f%2:
        return (1,)
    a=isqrt(8*f)//2
    return tuple(b for b in range(-2*a,2*a+1,2) if
                 2*b*b<=f*f and (f!=4 or b>=0))


def moving():
    tested=[]
    for i,k in product(range(1,7),range(1,61)):
        J=degree(i,k)
        if norm(J)%5 or pos((J[0]-60,J[1])):continue
        p=quotient((1,0),J)
        w=trace(p)
        if not Q(21,100)<w<1:continue
        if 5*max(Q(0),Q(3,4)-w)**2/2+25*p[1]**2>1:continue
        if (i,k)==(1,2):continue
        tested.append((i,k))
        for a,b in product(range(-22,23),range(-20,21)):
            if k%2 and (a,b)!=quotient(J,conj(J)):continue
            if not k%2 and (a%2 or b%2):continue
            y=quotient((a,b),J)
            t=trace(y)
            cost=trace(mul((a,b),y))
            if cost>8 or t*t>1:continue
            for f in range(4,16):
                x=1-w-Q(1,f)
                if x<=0 or 5*x*x/2+25*p[1]**2>1:continue
                for B in single(f):
                    z=Q(B,f)
                    q=1-t-z
                    if q*q/2+t*t+2*z*z>1 or q*q/x+cost+B*z>8:continue
                    assert any(5*(a*x+sign*q)**2/2+
                               25*(a*p[1]+sign*y[1])**2>cap*cap
                               for a,sign,cap in operators(5))
    return tested


def static_data(fs):
    # Group equal codegrees. Use the sum of indicator evaluations.
    choices=[]
    for f in sorted(set(fs)):
        n=fs.count(f)
        if not f%2:
            a=isqrt(8*f*n)//2
            bs=range(-2*a,2*a+1,2) if f!=4 else (0,2)
        else:
            bs=(n,)
        choices.append([(f,Q(b,n)) for b in bs])
    for row in product(*choices):
        v=dict(row)
        yield tuple(v[f] for f in fs)


def coarse():
    for c in (5,8,12,13):
        for fs in combinations_with_replacement(range(4,65),3):
            f,g,h=fs
            if g==4 or f>6 or g>9:continue
            x=1-sum(Q(1,i) for i in fs)
            if c*x*x>2 or x>Q(531,1000):continue
            for bs in static_data(fs):
                z=[b/i for b,i in zip(bs,fs)]
                q=1-sum(z)
                if q*q/2+2*sum(a*a for a in z)>1:continue
                if q*q/x+sum(b*a for b,a in zip(bs,z))>8:continue
                if any(c*(a*x+sign*q)**2>2*cap**2 for a,sign,cap in operators(c)):continue
                yield c,fs,bs


def v2(x):
    return (x&-x).bit_length()-1


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def blocks(c,g,h,pair,b):
    # Order P,H,A,g,h,k. Non-rational moving pairs are grouped.
    r,s=v2(g),v2(h)
    for t in partitions(6,-1):
        D,H,A,F,G,K=t
        if pair and (F!=G or (g==8 and F==A)):continue
        if K not in (D,H) and t.count(K)>1:continue
        if t.count(A)==1:continue
        if any(a%2 and t.count(p)>1+pair for a,p in ((g,F),(h,G))):continue
        if not pair:
            if (r<2 and F==A) or (s<2 and G==A):continue
            if any(i<j and t[i]==t[j] and (fa+fb-2*(ba-bb))%8
                   for i,(fa,ba) in enumerate(zip((4,g,h),b),2)
                   for j,(fb,bb) in enumerate(zip((4,g,h),b),2)):continue
            if any(e==1 and (t.count(p)!=2 or p==K or
                             (p in (D,H) and c==5))
                   for p,e in ((F,r),(G,s))):continue
        yield t


@cache
def indicators(t):
    # Integral Y with block sums 2,0,... and at most four squares.
    D,H,A,F,G,K=t
    d=(D,D,H,H,A,F,G,K)
    result=[]
    for j in range(4,8):
        if d[j]==A:
            result.append(tuple(2*int(i==j) for i in range(8)))
    for j,k in combinations(range(8),2):
        if d[j]==d[k]==A:
            result.append(tuple(int(i in (j,k)) for i in range(8)))
    for j in range(8):
        for z in combinations([i for i in range(8) if i!=j],3):
            if sorted(d[i] for i in z)==sorted((A,A,d[j])):
                result.append(tuple(int(i in z)-int(i==j) for i in range(8)))
    return [y for y in result if y[0]==y[1] and y[2]==y[3] and
            (K in (D,H) or not y[7])]


@cache
def columns(g,h,pair,x,t):
    D,H,A,F,G,K=t
    r,s=v2(g),v2(h)
    result=set()
    def tail(f,l):
        return (-1,1) if v2(f)==l else (0,) if f%2 else (-2,0,2)
    for l in (max(2,r,s),100):
        opts=((-1,0,1),(-1,1,3) if l==2 else (0,2),
              tail(g,l),tail(h,l),range(-2,3) if K in (D,H) else (0,))
        for a,L,b,f,k in product(*opts):
            if pair and b!=f:continue
            if (g*b)%4 or (h*f)%4:continue
            if any(sum(i for i,j in zip((2,2*a,L,b,f,k),t) if j==z)
                   !=4*int(z==A) for z in range(max(t)+1)):continue
            U=(1,1,a,a,L,b,f,k)
            R=dot(U,U)
            if R>8+2*L:continue
            for Y in indicators(t):
                if Y[0]!=x or (pair and Y[5]!=Y[6]):continue
                if (Y[5] and g%4) or (Y[6] and h%4):continue
                if R>4+2*L+2*Y[4] or 2+Y[4]<abs(L):continue
                if (2*L-dot(U,Y))**2>(16-R)*(4-dot(Y,Y)):continue
                if R==8+2*L and Y[4]!=2:continue
                result.add((U,Y))
    return sorted(result)


def refine(c,g,h,pair,b,t,U,Y,last=None,loss=0,energy=0):
    # All data are in the limit. One-dimensional bounds on s and d.
    # An optional last codegree replaces the vanishing last position.
    # Positive allowances in the two projection tests give finite bounds.
    a0=Q(1,last) if last else Q(0)
    z=tuple(Q(i,f) for i,f in zip(b,(4,g,h)))+(a0*b[-1],)
    x=Q(3,4)-Q(1,g)-Q(1,h)-a0
    q=1-sum(z)
    bb=1-2*dot(z,z)
    if bb<q*q/2 or 8-dot(z,b)<q*q/x:return False
    a=(1,1,-1,-1,0,0,0,0)
    sp=(0,0,x,x,Q(1,2),Q(2,g),Q(2,h),2*a0)
    vp=(0,0,q,q,2*z[0],2*z[1],2*z[2],2*z[3])
    # Exact affine equalities A*s+B*d=C.
    eq=[]
    L,j,R=U[4],Y[4],dot(U,U)
    if R==8+2*L:
        eq.extend(((dot(a,U),0,2-dot(sp,U)),(0,dot(a,U),2-dot(vp,U))))
    if dot(Y,Y)==4:
        eq.extend(((dot(a,Y),0,1-dot(sp,Y)),(0,dot(a,Y),-dot(vp,Y))))
    for k in set(t):
        i=int(t[0]==k)-int(t[1]==k)
        u=(0,q-x,z[0]-Q(1,4),z[1]-Q(1,g),z[2]-Q(1,h),z[3]-a0)
        eq.append((-i,i,-sum(v for v,r in zip(u,t) if r==k)))
    sl,sh,dl,dh=Q(0),x,Q(-1),Q(1)
    diff=None
    for i,r,v in eq:
        if i and r:
            assert i==-r
            if diff is not None and diff!=Q(v,r):return False
            diff=Q(v,r)
        elif i:
            sl=max(sl,Q(v,i));sh=min(sh,Q(v,i))
        elif r:
            dl=max(dl,Q(v,r));dh=min(dh,Q(v,r))
        elif v:
            return False
    if dl>dh or sl>sh:return False

    def root(v):
        assert v>=0
        return Q(isqrt(int(v*10**12))+1,10**6)

    ds=root((Q(2,c)+2*energy-x*x)/4)
    sl=max(sl,x/2-ds);sh=min(sh,x/2+ds)
    if sl>sh:return False
    # Upper and lower bounds for d by affine functions of s.
    delta=root((2*bb-q*q)/4)
    upper=[(0,min(dh,q/2+delta))]
    lower=[(0,max(dl,q/2-delta))]
    if diff is not None:
        upper.append((1,diff));lower.append((1,diff))
    for h0,r,k in operators(c):
        mid=(r*h0*x+q)/2
        if Q(k*k,2*c)+Q(loss,2)<mid*mid:return False
        rad=root(Q(k*k,2*c)+Q(loss,2)-mid*mid)
        upper.append((-r*h0,mid+rad))
        lower.append((-r*h0,mid-rad))
    for o in (-1,1):
        B=2+j+o*L
        C=Y[0]+o
        if B==0:
            if C:return False
            lower.append((-2*o,-1))
        else:lower.append((-2*o,Q(C*C,B)-1))

    # I+S+V minus three times the induction Gram matrix of S.
    m=1+Q(L,4)+Q(j,2)-Q(3*R,16)
    if m<0:return False
    v=Q(1,2)+Y[0]-Q(3,4)*dot(sp,U)
    y=-Q(3,4)*dot(a,U)
    if not m:
        if y:
            sl=max(sl,-v/y);sh=min(sh,-v/y)
        elif v:return False
    # Quadratic lower bound for d, then affine elimination.
    f0=Q(3,2)*dot(sp,sp)-1
    f1=3*dot(sp,a)-1
    f2=Q(3,2)*dot(a,a)
    if m:
        f0+=v*v/(2*m)
        f1+=v*y/m
        f2+=y*y/(2*m)
    for r,h0 in lower:
        for R,H in upper:
            if r==R:
                if h0>H:return False
            elif r>R:sh=min(sh,Q(H-h0,r-R))
            else:sl=max(sl,Q(H-h0,r-R))
    if sl>sh:return False
    # Check on each interval where one affine upper bound is lowest.
    for R,H in upper:
        l,r=sl,sh
        for A,B in upper:
            if A==R:
                if H>B:r=l-1
            elif A<R:r=min(r,Q(B-H,R-A))
            else:l=max(l,Q(B-H,R-A))
        if l>r:continue
        u=min(r,max(l,(R-f1)/(2*f2)))
        if f0+(f1+f2*u)*u<=R*u+H:return True
    return False


def candidates():
    for c,(f,g,h),b in coarse():
        if f!=4 or g==h==6:continue
        # A repeated codegree can indicate a conjugate pair or two rational rows.
        if g==h:
            yield c,g,h,True,b
            for j in single(g):
                k=2*b[1]-j
                if j<=k and k in single(h):yield c,g,h,False,(b[0],j,k)
        else:
            yield c,g,h,False,b


def reduced():
    for c,g,h,pair,b in candidates():
        for t in blocks(c,g,h,pair,b):
            for U,Y in columns(g,h,pair,b[0]//2,t):
                if refine(c,g,h,pair,b,t,U,Y):
                    yield c,g,h,pair,b,t,U,Y


def five_columns():
    # q labels. When second=True a second rational five has entry r.
    for q,second in ((1,False),(1,True),(2,False)):
        for z,l,t,r in product(range(-6,7),repeat=4):
            if not second and r:continue
            if 2*z+q*l+t+r!=3*q:continue
            if 2*z*z+q*l*l+t*t+r*r+4*q*q>q*(5+4*l):continue
            if second and (r-l)%5:continue
            if q==1 and 5-l not in ((2,2*z,t,r) if second else (2,2*z,t)):continue
            if q==2 and 10-2*l not in (4,2*z,t):continue
            yield q,second,z,l,t,r


def run():
    print("Three fixed positions. Short moving pairs tested:",moving())
    data=list(coarse())
    print("Static lists with mean evaluations:",len(data))
    for c,(f,g,h),b in data:
        if f>4:assert (c,f,g,h,b) in ((8,5,5,10,(1,1,6)),(8,6,6,6,(2,2,2)))
        if g==h:
            assert g in (5,6,8)
            if g==6:assert c in (5,8)
        assert c in (5,8,12)
    rows=list(reduced())
    print("After block sums and projections:",len(rows))
    print("Discriminant and remaining codegrees:",sorted(set(z[:3] for z in rows)))
    for c,g,h,pair,b,t,U,Y in rows:
        assert U==(1,1,0,0,2,0,0,0) and Y==(1,1,0,0,0,0,0,0)
        if c==5:
            assert g==5 and h in (5,7,8,12,16)
            if h in (8,16):
                assert t[0]==t[2]!=t[1]==t[4]
                assert b[2]==h//2-2
    print("Five columns:",list(five_columns()))


if __name__=="__main__":
    run()
