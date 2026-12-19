"""Rays of sextic d-numbers from one norm-one ratio.

An exponent vector defines a primitive integral reciprocal Z with
Galois-invariant ideal. The actual reciprocal has shape Z/L.
The first trace tests compute divisors of a gcd for L.
"""

from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod, lcm

from integral import factors, divisors
from octic import R, up
from octic_units import BITS, S, I, ilog
from octic_rays import dot, inverse, normalized, mul, grid
from quartic_field import reduce_basis
from oddsextic import disc, fourier
from sextic import fields, trace
from sextic_units import DATA, N, M, logs, cubic_roots

B = 1<<48
ERR = up(B,10**6)
HEIGHT = 1024
SECOND = 128


def sixth(x):
    h = isqrt(x)
    y = 1<<up(h.bit_length(),3)
    while True:
        t = (2*y+h//(y*y))//3
        if t>=y:
            assert y**6==x
            return y
        y = t


def primitive(d,b,P,U):
    """Compute a primitive generator Z with sigma(Z)/Z the input unit."""
    r = cubic_roots(b,tuple(P))
    v = I(d).sqrt()
    c,h,a,g,j,x,y = U
    f = [I(1)]
    for i in range(5):
        t = r[i%3]
        z = (h+a*t+g*t*t+(-1)**i*v*(j+x*t+y*t*t))/c
        f.append(f[-1]*z)
    w = sum(f)
    u = prod(w/t for t in f)
    n = u.hi//S
    assert n==up(u.lo,S) and n
    e = []
    for p,k in factors(d*b):
        l,t = n,0
        while l%p==0:
            t += 1
            l //= p
        e.append((-t)%6)
    z = sixth(n*prod(p**i for (p,k),i in zip(factors(d*b),e)))
    return [z*t/w for t in f],e


def matrices(d,b,P,U):
    L = logs(d,b,P,U)
    A = [tuple(sum(t)>>(N-48) for t in zip(*L[:j])) for j in range(1,6)]
    assert max(sum(abs(x)*B for x in row) for row in inverse(A))<=3
    assert 5*2*4*HEIGHT<ERR
    return A


class Powers:
    def __init__(self,d,b,P,U):
        V,E = zip(*(primitive(d,b,P,u) for u in U))
        self.E = list(zip(*E))
        self.primes = [p for p,k in factors(d*b)]
        @lru_cache(None)
        def at(i,j,n):
            if n==0:
                return S,S,-BITS
            if abs(n)==1:
                w = V[j][i]
                if n<0:
                    w = I(1)/w
                return normalized(w.lo,w.hi,-BITS)
            a = n//2
            return mul(at(i,j,a),at(i,j,n-a))
        self.at = at

    def data(self,x):
        f = l = n = 1
        for p,r in zip(self.primes,self.E):
            j,k = divmod(dot(x,r),6)
            n *= p**k
            if j>0:
                l *= p**j
            elif j<0:
                f *= p**-j
        k = l.bit_length()+BITS
        a = normalized((f<<k)//l,up(f<<k,l),-k)
        assert a[0]>0
        v = []
        for i in range(6):
            t = a
            for j,h in enumerate(x):
                if h:
                    t = mul(t,self.at(i,j,h))
            v.append(t)
        return n,v


def points(A,P,top,low,lost):
    # lost is None, or the position of the largest nonprincipal
    # log if its upper bound is substantially larger than the others.
    J = [i for i in range(5) if i!=lost]
    k = len(J)
    t = top[1:] if lost is not None else top
    V = up(max(k*dot(x,x)-sum(x)**2
               for x in product(*[(low-ERR,b+ERR) for b in t])),k*B*B)
    H = (P+1)**2
    T = (up(top[0],B)+1)**2 if k==4 else 1
    L = [tuple(int(i==j) for i in range(5)) for j in range(5)]

    @lru_cache(None)
    def linear(x):
        return tuple(dot(row,x) for row in A)
    def form(x,y):
        a,c = linear(x),linear(y)
        m,n = [a[i] for i in J],[c[i] for i in J]
        s,t = sum(m),sum(n)
        d = (k*a[lost]-s)*(k*c[lost]-t) if k==4 else 0
        return Q((k-1)*H*T*k*(k*dot(m,n)-s*t)+V*(T*s*t+H*d))
    radius = 5*k*k*B*B*H*T*V
    G = reduce_basis(L,form)
    # Rational square bounds with outward integer rounding.
    r0 = 1<<64
    mu = []
    for i,row in enumerate(G):
        h = lcm(*(r[i].denominator for r in G[i+1:]))
        s = Q(row[i]*r0,radius*h*h)
        mu.append((h,s.numerator,s.denominator,
                   [(j,int(G[j][i]*h)) for j in range(i+1,5)]))
    mat = [linear(v) for v in L]
    x = [0]*5
    def recurse(i,room,t):
        h,a,b,pairs = mu[i]
        drift = sum(w*x[j] for j,w in pairs)
        r = isqrt(((room+1)*b-1)//a)
        lo,hi = up(-drift-r,h),(r-drift)//h
        if not any(x[i+1:]):
            lo = max(0,lo)
        row = mat[i]
        for z in range(lo,hi+1):
            x[i] = z
            u = tuple(y+z*l for y,l in zip(t,row)) if z else t
            if i:
                yield from recurse(i-1,room-a*(z*h+drift)**2//b,u)
            elif min(u)>=-ERR:
                yield u,x,L
            elif max(u)<=ERR:
                yield tuple(-w for w in u),[-z for z in x],L
    yield from recurse(4,r0,(0,)*5)


def ranges(X,cap,upper,positive,second=0):
    top = [ilog(I(j*R)/u)[1] if u else SECOND*B for j,u in enumerate(X,1)]
    if second:
        top[1] = second*B
    low = -ilog(I(R-X[4])/R)[1]
    P = min(HEIGHT,up(top[0],B) if X[0] else HEIGHT)
    if upper:
        P = min(P,upper.bit_length())
    if not positive:
        if X[1] or second:
            # Use the discriminant of the signed dimension image.
            r = up(sum(3*(5-j)*v for j,v in enumerate(top[1:])),B)
            assert r<=HEIGHT
            P = min(P,r)
        else:
            P = min(P,SECOND)
    else:
        assert X[1]
    top = [min(u,P*B) for u in top[1:]]
    return P,top,low


def coarse(d,b,positive,T,u,top,grid):
    # Discard by separately bounding the three absolute Fourier sums.
    z = [grid[t%8192]>>(-(t//8192)) for v in (0,)+u
         for t in [(v-top)>>(48-13)]]
    x = sum(z)
    for h,j in ((lcm(d,b),1),(b,2),(d,3)):
        # Each integer weight has error <= 2^20 on scale 2^32.
        m = abs(sum(z[i]*(2,1,-1,-2,-1,1)[(j*i)%6] for i in range(6)))
        s = abs(sum(z[i]*(0,1,1,0,-1,-1)[(j*i)%6] for i in range(6)))
        a = max(m-(12<<20),0)**2+3*max(s-(6<<20),0)**2
        if T*T*h*a>4*(1 if positive or h%2 else 4)*R**2*(x+(6<<20))**2:
            return False
    return True


def examine(record,f,positive=False,second=0):
    d,b,P,U = record
    A = matrices(*record)
    pw = Powers(*record)
    H,top,low = ranges(*f,positive,second)
    T = trace(d,positive)
    table = grid()
    count = good = keep = 0
    ans = {}
    for lost in (range(5) if top[0]>top[1]+4*B else [None]):
        for u,x,L in points(A,H,top,low,lost):
            count += 1
            if lost is not None and u[lost]>min(u)+2*ERR:
                continue
            t = sorted(u)
            if t[-1]+low>H*B+ERR or any(a+b+2*ERR<t[-1]+low for a,b in zip(t,top)):
                continue
            good += 1
            if not coarse(d,b,positive,T,u,max(t[-1],0),table):
                continue
            keep += 1
            v = tuple(dot(row,x) for row in zip(*L))
            n,a = pw.data(v)
            for row in tests(d,b,v,n,a,T,positive,f):
                ans[v,row[0]] = row
    return (H,count,good,keep),ans

def frac(a,b,k):
    if k>=0:
        return (a<<k)//b
    return a//(b<<-k)


def integer_sum(A):
    # Each nonnegative term is (lo,hi,den,exponent).
    x = sum(frac(l,b,h+8) for l,r,b,h in A)
    y = sum(frac(r,b,h+8)+1 for l,r,b,h in A)
    assert x>>8==y>>8 or y-x<256
    assert up(x,256)==y>>8
    return y>>8


def moment(a,i,j):
    rows = []
    for k,(x,y,l) in enumerate(a):
        u,v,m = a[(i+k)%6]
        s,t,r = a[(j+k)%6]
        z = m+r-l+8
        rows.append((frac(u*s,y,z),frac(v*t,x,z)+1))
    r,s = map(sum,zip(*rows))
    assert up(r,256)==s>>8
    return s>>8


def gcd_test(a,C):
    h = 0
    for i,j in [(2,2),(4,4),(2,4)]+list(product((2,4),(1,3,5))):
        h = gcd(h,moment(a,i,j)-C)
        if 0<h<=C:
            return 1
    return h


def scales(h,C,T,n,delta):
    m = prod(p**up(v,6) for p,v in factors(delta*n))
    m = lcm(m,2)
    if h and h%m:
        return
    high = C*R//T
    if h and h//C<high//m:
        assert h//C<10**7, ("quotient",h//C,C)
        for j in range(1+h//(high+1),h//(C+1)+1):
            if h%(m*j)==0:
                yield h//j
    else:
        assert high//m<10**7, ("multiple",high//m,C)
        yield from range(m*(1+C//m),high+1,m)


def tests(d,b,v,n,a,T,positive,f):
    C = integer_sum([(x,y,1,l) for x,y,l in a])
    h = gcd_test(a,C)
    if h==1:
        return
    delta = disc(d,b)
    for L in scales(h,C,T,n,delta):
        H = L**6//n
        if H<6*delta or (f[2] and H>f[2]):
            continue
        if H*(L-C)<2*L*delta:
            continue
        z = [frac(x,1,e+128) for x,y,e in a]
        for l,(x,y,e) in zip(z,a):
            assert frac(y,1,e+128)<=l+1
        if R*z[0]>(f[1]*L<<128) or any(x+2<z[0] for x in z):
            continue
        if positive and any(x+2<=2*z[0] for x in z[1:]):
            continue
        if any((sum(sorted(z)[:i])+2*i)*R<(f[0][i-1]*L<<128) for i in range(1,6)):
            continue
        if any(t*max(0,fourier(z,i)-24*(C<<128)-144)>
               (L*L*(1 if t%2 or positive else 4)<<256)
               for i,t in enumerate([lcm(d,b),b,d],1)):
            continue
        yield L,C,n,H


def ordinary(record,H):
    """Rays for D given a multiple H of its norm."""
    d,b,P,U = record
    A = matrices(*record)
    pw = Powers(*record)
    t = ilog(I(H))[1]
    top = [(t-ilog(I((6-j)**(6-j)))[0])//j for j in range(1,7)]
    high = up(top[0],B)
    low = 0
    table = grid()
    T = 2*R//3
    count = good = keep = 0
    ans = {}
    for u,x,L in points(A,high,top[1:],low,None):
        count += 1
        z = sorted(u)
        if z[0]<B-ERR or z[-1]>top[0]+ERR:
            continue
        if 6*z[-1]-sum(u)>t+11*ERR:
            continue
        if any(a+b+2*ERR<z[-1] for a,b in zip(z,top[1:])):
            continue
        good += 1
        if not coarse(d,b,False,T,u,z[-1],table):
            continue
        keep += 1
        v = tuple(dot(row,x) for row in zip(*L))
        n,a = pw.data(v)
        for row in tests(d,b,v,n,a,T,False,([0]*6,R,H)):
            if H%row[3]:
                continue
            ans[v,row[0]] = row
    return (high,count,good,keep),ans


def allowed(d,pw,v,s,positive):
    l,c,n,h = s
    if 7*c>=5*l:
        return True
    assert l<100000
    _,a = pw.data(v)
    z = sum((-1)**i*frac(x,1,e+128) for i,(x,y,e) in enumerate(a))
    w = Q(l-c,l)
    for m in divisors(l*l):
        if h%m**3 or m*w%d or m*w*w%1:
            continue
        r = int(m*w*w)-4
        if r<1 or d*isqrt(r*(r+4)//d)**2!=r*(r+4):
            continue
        if d*(Q(max(abs(z)-12,0)**2,l*l<<256)+Q(3*r,m))<=(1 if positive else gcd(d,4)):
            return True
    return False


def compare(record,f,g):
    d,b = record[:2]
    A = matrices(*record)
    pw = Powers(*record)
    ans = []
    for (v,l),s in f.items():
        for (u,m),t in g[s[3]].items():
            if u==v or s[3]%t[3]:
                continue
            if any(t[3]%p for p,k in factors(l) if s[3]%p==0):
                continue
            if any(dot(row,u)+2*ERR<dot(row,v) for row in A):
                continue
            a = pw.data(v)[1]
            c = pw.data(u)[1]
            ans.append((v,u,s,t))
            if not allowed(d,pw,v,s,False):
                continue
            assert any(Q(moment(c,i,i)-t[1],m)<Q(moment(a,i,i)-s[1],l)
                       for i in (2,4)),(d,b,v,u,s,t)
    return ans


def run():
    F = fields()
    assert set(F)=={(d,b) for d,b,P,U in DATA} and len(F)==len(DATA)
    sums = [[0]*4 for _ in range(3)]
    pairs = []
    for record in DATA:
        d,b = record[:2]
        f,g = F[d,b]
        L = {}
        for i in ([0,32] if not f[0][1] else [0]):
            z,w = examine(record,f,False,i)
            for j,a in enumerate(z[1:]):
                sums[0][j] += a
            L.update(w)
        sums[0][3] += len(L)
        if g:
            z,w = examine(record,g,True)
            for j,a in enumerate(z[1:]+(len(w),)):
                sums[1][j] += a
            pw = Powers(*record)
            for (v,l),s in w.items():
                print("Positive sextic",d,b,v,s)
                assert not allowed(d,pw,v,s,True)
        other = {}
        for h in sorted({s[3] for s in L.values()}):
            z,w = ordinary(record,h)
            other[h] = w
            for j,a in enumerate(z[1:]+(len(w),)):
                sums[2][j] += a
        for row in compare(record,L,other):
            pairs.append((d,b,*row))
    print("Sextic counts, signed, positive and ordinary",sums)
    for row in sorted(pairs):
        print("Sextic comparison",*row)
    print("Sextic matched dimensions after final tests",0)


if __name__=='__main__':
    run()
