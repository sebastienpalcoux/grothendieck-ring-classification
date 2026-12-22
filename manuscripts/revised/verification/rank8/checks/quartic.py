"""Rank eight, one invertible, noncommutative algebra, quartic dimension.

All loops use bounds derived in the manuscript. Arithmetic uses integers
and fractions, including outward rounding for the conductor tests.
"""
from fractions import Fraction as Q
from math import gcd, isqrt, prod, lcm
from itertools import product, combinations
from collections import Counter
from functools import cache

from quartic_field import (
    ONE, Field, squarefree, square_root, quadratic_disc, rays, fourier_num,
    plus, minus, scale, divide, galois_units, scale_gcd, Dimension,
    hnf, sphere, integral_basis
)

LIMIT = 625
HEIGHT = 10**110
B = 10**8


def root(x, n=2):
    """Least strict upper bound on x^(1/n) on the 1/B grid."""
    assert isinstance(x,(int,Q))
    x = int(x*B**n)
    if n == 2:
        return Q(isqrt(x)+1,B)
    lo, hi = 0, 1 << (x.bit_length()//n+1)
    while lo+1 < hi:
        m = (hi+lo)//2
        if m**n <= x:
            lo = m
        else:
            hi = m
    return Q(hi,B)


@cache
def projection(d, m=1, order=2):
    return root(Q(m*gcd(d,order),d))


def conductors(limit=LIMIT):
    ns = [i for i in range(1,limit) if squarefree(i)]
    for k in ns[1:]:
        a = quadratic_disc(k)
        if a >= limit:
            continue
        for n in ns[1:]:
            b = quadratic_disc(n)
            c = quadratic_disc(k*n//gcd(k,n)**2)
            if a < b < limit and b < c:
                yield a,b,c
        if not all(k%p for p in range(3,k+1,4)):
            continue
        for n in ns:
            if gcd(k,n) != 1:
                continue
            if k%2==0:
                b = 2*a*n
            elif n%2 and (k%8==1)==(n%4==1):
                b = a*n
            else:
                b = 4*a*n
            if b < limit:
                yield a,b,b


def dyadic(ds):
    # Necessary condition for a residue field containing F_4.
    a,b,c = ds
    return any(d%8==5 for d in ds) or (b==c and b%2)


def field_test(ds):
    a,b,c = ds
    s = Q(1,2) if dyadic(ds) else Q(3,5)
    norm = 5*a*b*c
    pmax = root(Q(4,norm)/s,3)
    if 4*pmax+sum(map(projection,ds)) < s:
        return False
    if b!=c or (a,b) not in (
            (13,91),(13,143),(13,260),(17,136),(29,116),(40,80)):
        return True
    # For these additional cyclic pairs check both absolute estimates
    # and, if necessary, the relative discriminant estimate.
    pp=pmax
    for _ in range(2):
        w=[s-projection(d,m,1) for d,m in zip(ds,(1,2,2))]
        assert min(w)>0
        pp=min(pp,1/(norm*prod(max(v/4,v/2-pp) for v in w)))
    assert 4*pp+sum(projection(d,1,1) for d in ds) < s
    assert 4*pmax+sum(map(projection,ds)) < Q(3,4)
    h = (s-projection(a,1,4))/4
    j = (s-projection(b,2,4))/4
    assert min(h,j)>0
    assert projection(b)*(projection(a)+projection(b,2))*root(a)<2*b*h*j
    return False


def scales(K, w, n):
    """Enforce Tr(1/D)=1-2/b and integrality of the common units."""
    if n>HEIGHT:
        return
    adj=K.adjugate(w)
    # s >= 1/2, h >= 1
    if adj[0]<2*n:
        return
    f=fourier_num(K,adj)
    if any(d*v > 8*gcd(d,2)*adj[0]**2 for d,v in zip(K.ds,f)):
        return
    if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):
        return
    if not K.cyclic and any(K.raw(w,g)[i]==0
                            for i,g in enumerate(K.orbit(w)[1:],1)):
        return
    units=galois_units(K,w,adj,n)
    C=0
    for j in K.axes:
        h0=scale_gcd(K,adj,n,units,j)
        if not h0:
            return
        C=gcd(C,h0)
    lo,hi=adj[0]//(4*n)+1,adj[0]//(2*n)
    if hi<lo:
        return
    if hi<=C//lo:
        H=(h for h in range(lo,hi+1) if C%h==0)
    else:
        H=(C//k for k in range((C+hi-1)//hi,C//lo+1) if C%k==0)
    for h in H:
        N=n*h**4
        if not 5*K.disc <= N <= HEIGHT or N%K.disc:
            continue
        if any(d*v > 32*gcd(d,2)*(n*h)**2 for d,v in zip(K.ds,f)):
            continue
        b=Q(8*n*h,4*n*h-adj[0])
        if b.denominator>1 or (b==4 and not dyadic(K.ds)):
            continue
        yield int(b),Dimension(K,scale(w,h),N)


def matrix_test(b,D):
    K=D.K
    r=square_root(D.n//K.disc)
    if not r:
        return False
    if any(x.denominator>1 for x in D.norm_lower()):
        return False
    if b==4:
        if r%16:
            return False
        for u in D.units:
            v=minus(u,ONE)
            if any(t%2 for t in v) or not K.integral(divide(v,2)):
                return False
    return True


def signed(D):
    """Every possible E for a failure of descent in a surviving ray."""
    K=D.K
    cap=D.w[0]//4
    for w,n in rays(K,cap,cap,cap):
        if any(K.sign(minus(w,g))<0 for g in K.orbit(w)[1:]):
            continue
        A=K.adjugate(w)[0]
        # Tr(1/E)=z/(mh)=1-1/(2u), so mh-z divides z.
        g=gcd(A,4*n)
        z,m=A//g,4*n//g
        for t in range(1,isqrt(z)+1):
            if z%t:
                continue
            for l in {t,z//t}:
                if (l+z)%(2*l) or (l+z)%m:
                    continue
                h=(l+z)//m
                M=n*h**4
                if M%D.n:
                    continue
                e=scale(w,h)
                if K.sign(minus(D.w,e))<=0:
                    continue
                num=K.mul(e,D.adj)
                if any(x%D.n for x in num):
                    continue
                alpha=divide(num,D.n)
                if not K.integral(alpha):
                    continue
                if any(K.sign(minus(g,alpha))<=0 for g in K.orbit(alpha)[1:]):
                    continue
                E=Dimension(K,e,M)
                if any(c*v>gcd(c,4) or c*(2*r+v)>4
                       for c,r,v in zip(K.ds,D.squares,E.squares)):
                    continue
                if all((E.trace(g)-D.s).denominator==1 for g in K.orbit(alpha)):
                    yield E
def intersect(K, rows, form):
    # All elements of the maximal order pairing integrally with each row.
    G=integral_basis(K.ds)
    for r in rows:
        y=[form(x,r) for x in G]
        m=lcm(*(a.denominator for a in y))
        H=hnf([(int(a*m)%m,*x) for x,a in zip(G,y)]+[(m,0,0,0,0)])
        G=[x[1:] for x in H[1:]]
        assert len(G)==4
    return G


def frames(D):
    K=D.K

    def form(v,w):
        return D.trace(K.mul(v,w))

    def H(v,w):
        return 4*form(v,w)

    U=[x for x in sphere(intersect(K,D.units,form),form)
       if not form(x,ONE) and K.sign(x)>0]
    for x in sphere(intersect(K,D.units,H),H):
        if H(x,ONE)!=1 or K.sign(minus(x,scale(ONE,2)))<=0:
            continue
        y=minus(x,ONE)
        if len(set(K.orbit(x)))!=4 or H(K.mul(x,x),x)%2:
            continue
        for u,v in combinations(U,2):
            if form(x,u) or form(x,v) or form(u,v):
                continue
            if any(form(K.mul(z,z),z)<0 for z in (u,v)):
                continue
            yield x,y,u,v


def check_indicators(D):
    K=D.K
    for x,y,u,v in frames(D):
        assert K.ds==(5,8,40)
        for A in (x,y):
            # A is the common dimension of the two noncentral self-duals
            # with odd trace, and x+y the third noncentral self-dual.
            r=plus(scale(A,2),plus(x,y))
            for i,j,k in product((-1,1),repeat=3):
                nu=plus(plus(ONE,scale(r,i)),plus(scale(u,j),scale(v,k)))
                y0=K.mul(D.adj,nu)
                # Numerators of 1/D and nu/D in the same basis.
                if 5*abs(y0[1])>4*D.n:
                    continue
                if any(d*(2*abs(a)+abs(b)) > 8*D.n
                       for d,a,b in zip(K.ds,D.adj[1:],y0[1:]) if d%2==0):
                    continue
                yield nu


def finite():
    cs=Counter()
    profiles=Counter()
    final=[]
    for ds in conductors():
        if not field_test(ds):
            continue
        cs[ds[1]==ds[2]]+=1
        K=Field(ds)
        for w,n in rays(K,HEIGHT,150,10**4 if 8 in ds else 150):
            cs['rays']+=1
            for b,D in scales(K,w,n):
                profiles[b]+=1
                if matrix_test(b,D):
                    assert b==4
                    final.append(D)
    print('Quartic fields (biquadratic, cyclic), rays:',cs[False],cs[True],cs['rays'])
    print('Matrix codegrees before square and order tests:',sorted(profiles.items()))
    for D in final:
        print('Quartic candidate',D.K.ds,D.w,D.n)
        assert not list(signed(D))
        print('  positive frames',len(list(frames(D))))
        assert not list(check_indicators(D))
    print('Quartic finite survivors: 0')

# In a pair of phases, 2 denotes i. Inversion of both is immaterial.
def modes(ds):
    a,b,c=ds
    for i,d in enumerate(ds):
        f2=lambda t: 0 if t%2==0 else (1 if t%8 in (1,7) else -1)
        f3=lambda t: (t+1)%3-1
        if not i or b!=c:
            yield d,f2(d),f3(d)
        elif a==5:
            n=d//(5 if d%2 else 20)
            yield d,2*f2(n) if d%2 else 0,2*f3(n)
        elif a==8:
            yield d,0,2*f3(d//16)
        elif a==13:
            assert d in (39,52)
            yield d,2 if d==39 else 0,0 if d==39 else -1
        else:
            assert (a,d) in ((17,17),(17,85),(41,41))
            yield d,(1 if d==85 else -1),2


@cache
def cost(mode,l,m,three):
    d,g,h=mode
    def norm(x,y,z):
        u=x+(g*y if abs(g)==1 else 0)+(h*z if abs(h)==1 else 0)
        v=(Q(g*y,2) if abs(g)==2 else 0)+(Q(h*z,2) if abs(h)==2 else 0)
        return u*u+v*v
    def two(t,z):
        if not d%2:
            return max(4*m*m*t*t,norm(t*l,0,z))
        return max(norm(t*l,t*m,z),norm(-t*l/2,t*m,-z/2),norm(0,t*m,0))
    t=Q(1)
    if not three:
        return root(two(t,Q(0))/d)
    if not d%3:
        return root(max(two(t,Q(0)),Q(3))/d)
    return root(max(t,two(t,t),two(-t/3,t))/d)


# Coefficients in twentieths for S,V and a coefficient 1 for the third
# rotation when specified. Small integer sets are given explicitly.
TWOS=[(1,0),(0,1),(1,-1),(2,-1)]+[(Q(i,2),1) for i in range(2,17)]
THREES=[(Q(i,20),Q(j,20)) for i,j in (
    (29,19),(36,18),(44,17),(48,17),(52,16),
    (60,15),(60,20),(76,14),(32,14),(120,60),(87,27))]
TOL=Q(1,10**12)


def high():
    allowed=[]
    for ds in conductors():
        if sum(projection(d,1,1) for d in ds)+TOL<Q(1,2):
            continue
        if not field_test(ds):
            continue
        M=list(modes(ds))
        for b,s,y in ((4,Q(1,2),0),(4,Q(1,2),1),(5,Q(3,5),Q(3,5)),
                      (6,Q(2,3),Q(1,3)),(6,Q(2,3),Q(2,3)),
                      (7,Q(5,7),Q(5,7)),(8,Q(3,4),Q(1,2))):
            if b==4 and not dyadic(ds):
                continue
            if any(l*s+m*y>sum(cost(d,l,m,False) for d in M)+TOL for l,m in TWOS
                   if m>=0 or b<6):
                continue
            third=Q(1,2) if b==6 and y==Q(2,3) else s
            w=max(l*s+m*y+third-sum(cost(d,l,m,True) for d in M)-TOL
                  for l,m in THREES)/4
            allowed.append((ds,b,y,w))
    return allowed

def small_pair():
    # q_0+q_1 <= 10^-6. Grid coordinates for q_3,p_2,p_1.
    # The upper endpoints have one extra unit in each index.
    n=200
    counts=[0,0]
    for x in range(n//20,14*n//100+1):
        j=n//2-2-x   # q_2 >= j/n
        t=isqrt(20*((j-1)**2+(x-1)**2))
        if t>2*n:
            continue
        for y in range(n//2+1):
            h=20*max(0,y-1)**2
            if h+n*t>2*n*n:
                break
            for z in range(n//10,n//2-y+1):
                w=max(0,abs(2*z+y-n//2)-4)
                if h+20*w**2+n*t>2*n*n:
                    continue
                counts[0]+=1
                a,b=Q(y+1,j),Q(n//2-y-z,x)
                if (z+2)+(n//2-x)*b+(x+1)*a<3*n//2:
                    continue
                counts[1]+=1
                assert (2*Q(z+1,n)+b/2)*a<Q(1,2)
    print('Cyclic small-pair boxes after projection and first trace:',*counts)


def vectors(r,k=5):
    if k==0:
        if not r:
            yield ()
        return
    for i in range(-isqrt(r),isqrt(r)+1):
        for x in vectors(r-i*i,k-1):
            yield (i,)+x


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def six():
    # Matrices up to signs, followed by a test of the dimension relation.
    count=0
    for t,L,T in [(0,4,(2,1,1,1,1)),(1,5,(2,1,1,0,0))]:
        u=2*L-t*t-6
        A=[x for x in vectors(2*u*(6-u)) if dot(x,T)==-2*t*u and
           all((a-t*b)%2==0 for a,b in zip(x,T))]
        C=[x for x in vectors(2*u) if dot(x,T)==0]
        for a,c in product(A,C):
            if dot(a,c):
                continue
            rows=list(zip(T,a,c))
            if any((i*y-j*x)%(2*u) or (u*l*m+i*x+6*j*y)%(2*u)
                   for l,i,j in rows for m,x,y in rows):
                continue
            vals=[(l*l*u+i*i+6*j*j)//(2*u) for l,i,j in rows]
            if any(v>=6 or (v-l)%2 for v,l in zip(vals,T)):
                continue
            count+=1
            for signs in product((1,-1),repeat=6):
                def passes(row):
                    lo=sum(min(100*z,115*z) for z in (i*j for i,j in zip(row,signs)))
                    hi=sum(max(100*z,115*z) for z in (i*j for i,j in zip(row,signs)))
                    return lo<=0<=hi
                assert not all(passes(r) for r in [(2*t,)+T,(2*u,)+a,(0,)+c])
    print('Matrix codegree six, arrays before the dimension test:',count)


def run():
    small_pair()
    six()
    finite()
    hh=high()
    assert not any(b>=7 for ds,b,y,w in hh)
    assert all(w>Q(15,100) or (b==6 and y==Q(1,3) and w>Q(1375,10000))
               for ds,b,y,w in hh if b>=5)
    assert all(y==0 for ds,b,y,w in hh if b==4)
    f=sorted(ds for ds,b,y,w in hh if b==4 and w<=Q(1001,10000))
    print('Quartic high, matrix codegree 4, fields:',len(f),f)


if __name__=="__main__":
    run()
