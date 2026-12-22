"""Exact local order, rotation and spectral tests for the real field of conductor 48."""
from fractions import Fraction as F
from math import isqrt, prod
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

source = Path(__file__).resolve()
poly = (1, 0, -16, 0, 20, 0, -8, 0, 1)
units = [(0,0,8,0,-6,0,1,0), (0,-1), (0,-7,0,14,0,-7,0,1),
         (1,-8,0,14,0,-7,0,1), (-1,3,0,-1), (2,7,-9,-14,6,7,-1,-1),
         (-2,8,9,-6,-6,1,1,0)]
e1 = (-4,-9,82,75,-52,-46,8,7)
e2 = (-1,0,21,0,-13,0,2,0)


def mul(a,b,p=poly):
    w = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            w[i+j] += x*y
    while len(w)>=len(p):
        d = w.pop()
        for j,c in enumerate(p[:-1],1-len(p)):
            w[j] -= d*c
    return tuple(w+[0]*(len(p)-1-len(w)))


def value(f,x):
    return sum(c*x**i for i,c in enumerate(f))


def roots():
    for j in range(-32,32):
        a,b = F(j,16), F(j+1,16)
        if value(poly,a)*value(poly,b)>=0:
            continue
        for _ in range(48):
            q = (a+b)/2
            if value(poly,a)*value(poly,q)<0:
                b = q
            else:
                a = q
        yield a,b


def signature(f,intervals):
    B = sum(abs(c)*i*2**i for i,c in enumerate(f))
    out = 0
    for a,b in intervals:
        v = value(f,a)
        assert abs(v)>B*(b-a)
        out = 2*out+int(v<0)
    return out


def algebra():
    # Multiplication matrices and the rational trace form.
    E = [tuple(int(i==j) for i in range(8)) for j in range(8)]
    def tr(x):
        return sum(mul(x,a)[i] for i,a in enumerate(E))
    def det(A):
        A = [list(map(F,r)) for r in A]
        d = 1
        for i in range(8):
            j = next(j for j in range(i,8) if A[j][i])
            if i!=j:
                A[i],A[j] = A[j],A[i]
                d = -d
            d *= A[i][i]
            for k in range(i+1,8):
                t = A[k][i]/A[i][i]
                A[k] = [x-t*y for x,y in zip(A[k],A[i])]
        return d
    a, b = (-1,), (2,0,-4,0,1)
    intervals = list(roots())
    assert len(intervals)==8
    signs = {0,255}
    for i,u in enumerate(units):
        assert abs(det([mul(u,v) for v in E]))==1
        if i!=1:
            a = mul(a,u)
        if i<3:
            b = mul(b,u)
        sig = signature(u,intervals)
        signs |= {s^sig for s in signs}
    assert (a,b)==(e1,e2) and len(signs)==128
    assert signature(e1,intervals)==signature(e2,intervals)==0
    # The unique prime at 3 has residue field of order 81.
    f = (-1,0,-1,0,1)
    t = E[0]
    for _ in range(40):
        t = tuple(c%3 for c in mul(t,e1,f))
    assert t==(2,0,0,0)
    T = [[F(tr(mul(u,v))) for u in E] for v in E]
    assert det(T)==2**24*3**4
    diagonal = []
    for i in range(8):
        diagonal.append(T[i][i])
        for j in range(i+1,8):
            for k in range(i+1,8):
                T[j][k] -= T[i][k]*T[j][i]/T[i][i]
    def split(t):
        n = 0
        while t.numerator%3==0:
            t /= 3
            n += 1
        while t.denominator%3==0:
            t *= 3
            n -= 1
        return n%2, (1 if t.numerator*t.denominator%3==1 else -1)
    ds = list(map(split,diagonal))
    assert prod((-1)**(v*w)*u**w*t**v for i,(v,u) in enumerate(ds)
                for w,t in ds[:i])==-1


def root_bounds(x):
    x = F(x)
    den = 10**14
    t = isqrt((den**2*x.numerator)//x.denominator)
    return F(t,den), F(t+1,den)


def angles(sign):
    a,b = root_bounds(2)
    a,b = sorted((sign*a,sign*b))
    return root_bounds((2+a)/4)[0],root_bounds((2+b)/4)[1]


co,si = angles(1),angles(-1)
zero = (F(0),)*7
tiny = F(1,10**9)
last = (1,F(1,2),F(5,8),1,0)
late = {(-2,-2,-2,-2,0,0), (-2,0,-2,-2,0,0), (0,-4,-2,-2,0,0)}


def norm(x,y):
    return root_bounds(x*x+y*y)[1]


def transform(x,A,m,n):
    # Sum over nonidentity sigma^j tau^k with conjugated character.
    b = [F(x), F(0)]
    for i,a in enumerate(A,1):
        r = -(m*(i//2)+2*n*(i%2))%4
        b[r%2] += a if r<2 else -a
    return b


def lower(s,weights,A=zero,B=zero,t=0,terminal=False):
    # v, w shift the two vacuum terms. h tests the upper bound on z_0.
    v,w,h,r,q,j,k,l,b = weights
    assert h>=0 and max(map(abs,weights))<10000
    g = h+t
    out = sum(A)+sum(B)+t+v+w-h/7
    x,y,a1,a2,c1,c2 = [F(f,4) for f in s]
    out += r*x+q*y
    out += min(j*(a1*C+a2*S)+l*(a2*C-a1*S)
               +k*(c1*C+c2*S)+b*(c2*C-c1*S) for C in co for S in si)
    for i,(d,m,n) in enumerate(((12,0,1),(8,2,0),(24,2,1),(16,1,0),(48,1,1))):
        a,c = transform(v,A,m,n)
        u,z = transform(w,B,m,n)
        R = root_bounds(F(1 if i<3 else 4,d))
        if n:
            f = R[1]*max(norm(a,c),3*abs(g)/2)
            e = 2*R[1]*norm(u,z)
        else:
            # A complex disk for each odd spectral vertex. The modulus is
            # convex in the radical R, so both endpoints suffice.
            if i==1:
                alpha,beta = (r,0),(q,0)
                re,im = -g,0
            else:
                alpha,beta = (j,-l),(k,-b)
                re,im = 0,-g
            f = e = F(0)
            for p in R:
                for scale in (p,-p/5):
                    for h1,h2 in ((1,1),(F(-1,3),1),(0,F(-1,2))):
                        f = max(f,norm(scale*(h1*a+h2*re)-alpha[0],
                                       scale*(h1*c+h2*im)-alpha[1]))
                        e = max(e,norm(2*scale*h1*u-beta[0],2*scale*h1*z-beta[1]))
        out -= last[i]*f+(1-last[i])*e if terminal else max(e,f)
    return out/8-tiny


def verify_data(patterns):
    lines = iter(source.with_suffix('.txt').read_text().splitlines())
    def read(n):
        items = tuple(map(F,next(lines).split()))
        assert len(items)==n
        return items
    counts = [0]*4
    for i,s in enumerate(patterns+[(-2,-2,-2,-2,0,0)]):
        *row,kind = map(int,next(lines).split())
        assert tuple(row)==s and 0<=kind<=3
        assert (kind==3)==(i==len(patterns))
        assert (kind==2)==(s in late and kind!=3)
        counts[kind] += 1
        def cut(A=zero,B=zero,t=0):
            return lower(s,read(9),A,B,t,kind==3)
        if not kind:
            assert cut()>F(1,10000)
            continue
        z = cut(t=1)
        row = read(15)
        l,m,M = row[0],row[1:8],row[8:]
        assert F(9,100)<l<z-tiny and l<F(1,7)
        for j in range(7):
            assert m[j]<M[j]
            e = tuple(F(int(k==j)) for k in range(7))
            assert cut([-m[j]*a for a in e],e)>0
            assert cut([M[j]*a for a in e],[-a for a in e])>0
        # Secants on each closed ratio interval.
        assert cut([a*b for a,b in zip(m,M)],
                   [-a-b for a,b in zip(m,M)])>-F(13,5)
        if kind==2:
            continue
        # Tangents to the squared ratios and convexity on [l,1/7].
        t,*r = read(8)
        assert 0<t<10000
        bound = cut([-a*a for a in r],[2*a for a in r],t)
        top = max(1+t/7,7-30*l-12*root_bounds(l*(1-6*l))[0]+t*l)
        assert bound>top+F(1,1000)
    assert not list(lines)
    return counts


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    algebra()
    assert 923879<co[0]*10**6<co[1]*10**6<923880
    assert 382683<si[0]*10**6<si[1]*10**6<382684
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'oct48'
        execute([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                 str(source.with_suffix('.cc')),'-o',str(binary)],check=True)
        reply = execute([str(binary)],stdout=PIPE,check=True,text=True)
    header,*rows = reply.stdout.splitlines()
    assert list(map(int,header.split()))==[533,377868,22058,524,8]
    patterns = []
    total = 0
    for row in rows:
        *s,n = map(int,row.split())
        assert len(s)==6 and n>0
        total += n
        patterns.append(tuple(s))
    assert len(set(patterns))==len(patterns)==27 and late.issubset(patterns)
    counts = verify_data(patterns)
    assert counts==[16,8,3,1]
    print("Conductor 48: 533 local orders, rotation pairs 377868,",total)
    print("27 patterns, spectral tests 16 + 8 + 3, final counts 22058, 524, 8.")


if __name__=='__main__':
    run()
