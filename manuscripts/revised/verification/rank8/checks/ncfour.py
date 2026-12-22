"""The four-dimensional scalar order for a matrix codegree four."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from math import gcd, isqrt
from manyorbits import square_part


def discriminants(n):
    return [m if m%4==1 else 4*m for m in range(2, n+1)
            if square_part(m)[0]==m and (m%4==1 or 4*m<=n)]


@lru_cache(None)
def circle(n):
    if n < 0:
        return ()
    return tuple((i,j) for i in range(-isqrt(n),isqrt(n)+1)
                 for j in sorted({isqrt(n-i*i),-isqrt(n-i*i)})
                 if i*i+j*j == n)


@lru_cache(None)
def rows(f):
    r = isqrt(f//2-1)
    return [(j,u,v) for j in range(-r,r+1) if j%2
            for u,v in circle(f-2-2*j*j)]


def dot(a,b):
    return 2*a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def motion(a,b):
    # Orthogonal direction on the nonunits in coordinates z,u,v.
    j,u,v=a
    k,r,t=b
    w=(u*t-v*r,2*(v*k-j*t),2*(j*r-u*k))
    if all(x<0 for x in w):
        w=tuple(-x for x in w)
    if min(w)<=0:
        return None
    g=gcd(w[0],2*w[1],2*w[2])
    return tuple(2*x//g for x in w)


def spectrum(f,g,h):
    s=Q(1,2)-Q(1,f)-Q(1,g)
    m=square_part(f*g*h)[0]
    for c in discriminants(int(2*(8/(7*s))**2)):
        if c % m or c*(7*s/8)**2>gcd(c,2):
            continue
        if c%8 != 5 and h%8 != 5:
            continue
        yield c,s


def rational():
    for f in range(5,200):
        for g in range(f,200):
            for c,s in spectrum(f,g,1):
                for a,b in product(rows(f),rows(g)):
                    if dot(a,b)!=-2:
                        continue
                    w=motion(a,b)
                    if w is not None:
                        yield (c,s,f,g,1,a,b,w)


def quadratic():
    # a/2 = means, b*sqrt(h)/2 = half differences
    for f in range(5,61):
        for h in discriminants(f):
            if 2*f % h:
                continue
            for c,s in spectrum(f,f,h):
                for j in range(isqrt(f//(4*h))+1):
                    for u,v in circle(2*f//h-8*j*j):
                        b=(2*j,u,v)
                        if h%8==5 and c%8!=5 and j%2==0:
                            continue
                        R=isqrt((f-4)//4)
                        for l in range(-R,R+1):
                            if (l-1-h*j)%2:
                                continue
                            for p,q in circle(2*f-8-8*l*l):
                                a=(2*l,p,q)
                                if (p-h*u)%2 or (q-h*v)%2 or dot(a,b):
                                    continue
                                w=motion(a,b)
                                if w is not None:
                                    yield (c,s,f,f,h,a,b,w)


def direction(params):
    c,s,f,g,h,a,b,w=params
    W=dot(w,w)
    if s*s*W*c>gcd(c,2)*(W+4*s):
        return
    base=tuple(-(Q(x,f)+Q(y,g) if h==1 else Q(x,f))/s for x,y in zip(a,b))
    return base,W


def signs(params):
    c,s,f,g,h,a,b,w=params
    q=direction(params)
    if not q:
        return
    base,W=q
    for eps,nu,nv in product((1,-1),repeat=3):
        vec=(2,nu,nv)
        Q0=s+Q(eps,4)
        if 2+eps+sum(u*v for u,v in zip(vec,base)) != 2*Q0/s:
            continue
        dx=sum(u*v for u,v in zip(vec,w))
        if not Q0:
            if not dx:
                yield eps,nu,nv,None
        elif dx:
            k=dx*s/(W*Q0)
            if k>0 and k.denominator==1:
                yield eps,nu,nv,int(k)

def quadratic17():
    """Character inversion at D=2340+648 sqrt(13), in increasing dimension."""
    # Twice the simple dimensions, as pairs (constant, coefficient of sqrt(13)).
    d=[(2,0),(12,4),(17,5),(17,5),(19,5),(19,5),(36,10),(44,12)]
    a=(1,2,-1,-1,0,0,-1,1)
    b=(1,1,0,0,1,1,1,-2)
    M=[(1,0,0,1),(0,0,0,0),(1,1,1,0),(1,-1,-1,0),
       (0,1,-1,-1),(0,-1,1,-1),(-1,0,0,1),(0,0,0,0)]
    def mult(x,y):
        return (x[0]*y[0]+13*x[1]*y[1], x[0]*y[1]+x[1]*y[0])
    def mat(x,y):
        return tuple(x[2*i]*y[j]+x[2*i+1]*y[2+j]
                     for i in range(2) for j in range(2))
    def coefficient(i,j,k):
        h,l=mult(mult(d[i],d[j]),d[k])
        v=Q(5*h-18*l,144)  # Trace in the quadratic field after division by 8D.
        v+=Q(a[i]*a[j]*a[k]+b[i]*b[j]*b[k],9)
        v+=Q(sum(x*y for x,y in zip(mat(M[i],M[j]),M[k])),4)
        assert v.denominator==1 and v>=0
        return int(v)
    I=range(8)
    N=[[[coefficient(i,j,k) for k in I]for j in I]for i in I]
    assert N[4][5]!=N[5][4] and max(x for R in N for row in R for x in row)==17
    return N


def run():
    # The conjugate case. The projection bounds r above since c*s^2>1.
    possible = set()
    residues = set()
    for row in quadratic():
        if not direction(row):
            continue
        base, W = direction(row)
        c,s,f,g,h,a,b,w = row
        possible.add((f,c,h,W))
        assert c == 5 and c*s*s>1
        upper = 4/(c*s*s-1)
        for k in range(1,isqrt(int(upper*s/W))+1):
            r = k*k*W/s
            if r%1 or square_part(int(r*(r+4)))[0] != 5:
                continue
            t = 2*base[0]+w[0]*k/s
            n = base[0]**2+base[0]*w[0]*k/s-Q(w[0]**2,W)/s
            if t%1==n%1==0:
                residues.add((int(t),int(n)))
    print('  Four, conjugate: (f,c,h,W)',sorted(possible),'trace and norm',sorted(residues))
    assert residues == {(4,-1)}

    final = set()
    last = set()
    for row in rational():
        for eps,nu,nv,k in signs(row):
            assert k is not None
            c,s,f,g,h,a,b,w = row
            base,W = direction(row)
            r = k*k*W/s
            if r%1 or r*(r+4)/c%1 or square_part(int(r*(r+4)/c))[0]!=1:
                continue
            t = 2*base[0]+w[0]*k/s
            n = base[0]**2+base[0]*w[0]*k/s-Q(w[0]**2,W)/s
            if t%1 or n%1:
                continue
            final.add((c,f,g,int(r),int(t),int(n)))
            if (t,n)==(36,-1):
                if w[1]<w[2]:
                    a,b,w=[(v[0],v[2],v[1]) for v in (a,b,w)]
                    nu,nv=nv,nu
                last.add((eps,nu,nv,k,tuple(sorted((a,b))),w))
    assert last=={(-1,1,1,1,((-1,1,2),(1,-2,1)),(10,12,4))}
    quadratic17()
    print('  Four, rational: (c,f,g,r,Tr z,N z)',sorted(final))
    assert final == {(13,5,45,1296,20,-17),(13,9,9,1296,20,-17),
                     (13,9,9,1296,36,-1)}


if __name__ == '__main__':
    run()
