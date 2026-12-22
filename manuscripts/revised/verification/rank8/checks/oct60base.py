"""The common mode at five, the square classes and the local orders at conductor 60."""
from fractions import Fraction as F
from math import isqrt, prod
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

source = Path(__file__).resolve()
poly = (1,0,-8,0,14,0,-7,0,1)
units = (
    (-2,0,9,0,-6,0,1,0), (0,-1,0,0,0,0,0,0),
    (0,-7,0,14,0,-7,0,1), (-1,-7,0,14,0,-7,0,1),
    (-2,1,9,0,-6,0,1,0), (-1,8,0,-14,0,7,0,-1),
    (-1,4,0,-13,0,7,0,-1)
)
r = (0,5,0,-5,0,1,0,0)
pi = (1,)+r[1:]
Y = (0,-3,0,1,0,0,0,0)
phi = (-2,0,9,0,-6,0,1,0)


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
    def norm(x):
        return det([mul(x,v) for v in E])
    def matrix(a):
        return [[F(tr(mul(mul(a,u),v))) for u in E] for v in E]
    def hasse(T,l):
        def split(t):
            n = 0
            while t.numerator%l==0:
                t /= l
                n += 1
            while t.denominator%l==0:
                t *= l
                n -= 1
            s = pow(t.numerator*t.denominator,(l-1)//2,l)
            return n%2, (1 if s==1 else -1)
        T = [row.copy() for row in T]
        ds = []
        for i in range(8):
            ds.append(split(T[i][i]))
            for j in range(i+1,8):
                for k in range(i+1,8):
                    T[j][k] -= T[i][k]*T[j][i]/T[i][i]
        return prod((-1)**(v*w*((l-1)//2))*u**w*t**v for i,(v,u) in enumerate(ds)
                    for w,t in ds[:i])
    intervals = list(roots())
    assert len(intervals)==8
    signs = {0,255}
    for u in units:
        assert abs(norm(u))==1
        sig = signature(u,intervals)
        signs |= {s^sig for s in signs}
    assert len(signs)==128
    assert det(matrix(E[0]))==2**8*3**4*5**6
    assert [abs(norm(x)) for x in (pi,r,Y)]==[16,81,25]
    assert mul(r,r)==(3,)+(0,)*7
    assert mul(Y,Y)==(0,)+phi[1:]
    factors = units+((-1,),pi,r,Y)
    keep = {}
    positive = 0
    for i in range(2048):
        a = E[0]
        for j,v in enumerate(factors):
            if i>>j&1:
                a = mul(a,v)
        if signature(a,intervals):
            continue
        positive += 1
        if i==121:
            assert value(poly,9)%59==0 and pow(value(a,9),29,59)==58
        T = matrix(a)
        if any(hasse(T,l)<0 for l in (3,5)):
            continue
        b = a
        if i&512:
            b = mul(a,r)
            assert all(t%3==0 for t in b)
            b = tuple(t//3 for t in b)
        # F_81, with the unique quartic factor modulo three.
        t = E[0]
        for _ in range(40):
            t = tuple(c%3 for c in mul(t,b,(-1,0,1,0,1)))
        assert t==(1 if i<600 else 2,0,0,0)
        u = a
        if i&256:
            u = mul(a,(-1,)+r[1:])
            assert all(t%2==0 for t in u)
            u = tuple(t//2 for t in u)
        keep[i] = u
    assert positive==16
    assert list(keep)==[567,590,1201,1224,1414,1535,1670,1791,1969,1992]
    # The sigma-ratio of the first two classes is outside O_F mod 2.
    sx = (0,7,0,-14,0,7,0,-1)
    for i in (567,590):
        u = keep[i]
        a = (0,)*8
        for c in reversed(u):
            a = mul(a,sx)
            a = ((a[0]+c)%2,)+tuple(t%2 for t in a[1:])
        for _ in range(29):
            a = tuple(t%2 for t in mul(a,u))
        assert any(a[1::2])
    return keep


def root_bounds(x):
    x = F(x)
    den = 10**14
    t = isqrt((den**2*x.numerator)//x.denominator)
    return F(t,den), F(t+1,den)


zero = (F(0),)*7
tiny = F(1,10**9)


def norm(x,y):
    return root_bounds(x*x+y*y)[1]


def transform(x,A,m,n):
    # Positions use sigma^{-j} tau^k and conjugated characters.
    b = [F(x), F(0)]
    for i,a in enumerate(A,1):
        r = (m*(i//2)+2*n*(i%2))%4
        b[r%2] += a if r<2 else -a
    return b


def lower(weights,A=zero,B=zero,t=0):
    x,y,h = weights
    assert h>=0 and max(map(abs,weights))<10000
    g = h+t
    total = sum(A)+sum(B)+t+x+y-h/7
    for d,m,n,f in ((12,0,1,1),(15,1,0,2),(20,1,1,2),(5,2,0,1),(60,2,1,1)):
        a,c = transform(x,A,m,n)
        u,z = transform(y,B,m,n)
        if d in (12,60):
            J = max(abs(a),2*abs(u),3*abs(g)/2)
        elif d==15:
            J = max(3*abs(g)/2,norm(u,z),norm(a+z,c-u),norm(-a/2+z,-c/2-u))
        elif d==20:
            J = max(2*norm(u,z),norm(a,c+g),norm(-a/3,-c/3+g))
        else:
            J = abs(a-u-g)
        total -= f*J*root_bounds(F(1,d))[1]
    return total/8-tiny


def both():
    lines = iter(source.with_suffix('.txt').read_text().splitlines())
    def read(n):
        s = tuple(map(F,next(lines).split()))
        assert len(s)==n
        return s
    def cut(A=zero,B=zero,t=0):
        return lower(read(3),A,B,t)
    l = F(127,1000)
    assert cut(t=1)>l+tiny
    m,M = read(7),read(7)
    for j in range(7):
        assert m[j]<M[j]
        e = tuple(F(int(i==j)) for i in range(7))
        assert cut([-m[j]*a for a in e],e)>0
        assert cut([M[j]*a for a in e],[-a for a in e])>0
    def secants(m,M):
        j,*x = next(lines).split()
        if j=='0':
            assert not x
            assert cut([a*b for a,b in zip(m,M)],
                       [-a-b for a,b in zip(m,M)])>-F(17,4)
            return 1
        j = int(j)-1
        t, = map(F,x)
        assert 0<=j<7 and m[j]<t<M[j]
        return secants(m,M[:j]+(t,)+M[j+1:])+secants(m[:j]+(t,)+m[j+1:],M)
    assert secants(m,M)==9
    assert 8-(root_bounds(6*(1-l))[1]-root_bounds(l)[0])**2>F(17,4)+tiny
    t,*a = read(8)
    assert 0<t<1000
    assert cut([-v*v for v in a],[2*v for v in a],t)>F(11,5)
    assert max(1+t/7,7-30*l-12*root_bounds(l*(1-6*l))[0]+t*l)<2
    assert not list(lines)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    both()
    keep = algebra()
    text = ''.join(' '.join(map(str,row))+'\n' for row in
                   units+tuple((i,)+v for i,v in keep.items()))
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'oct60base'
        execute([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                 str(source.with_suffix('.cc')),'-o',str(binary)],check=True)
        reply = execute([str(binary)],input=text,stdout=PIPE,check=True,text=True)
    header,*rows = reply.stdout.splitlines()
    data = dict(tuple(map(int,r.split())) for r in rows)
    assert int(header)==sum(data.values())==1138
    assert data=={4:2,6:5,8:50,10:11,12:490,14:10,16:456,20:86,24:28}
    print("Conductor 60: nine secants, ten classes, 1138 local orders.")
    print("By index exponent:",data)


if __name__=='__main__':
    run()
