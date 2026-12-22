"""Exact arithmetic for the octic profiles of conductors 105 and 165.

Run python3 oct105165.py to build and test the C++17 helper.
No algebra or optimization package is needed.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod
from pathlib import Path
import subprocess
import os
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit('This verification uses assertions.')

n = range(8)
I = tuple(tuple(int(i==j) for i in n) for j in n)
one = (1,)*8

def add(i,j):
    return ((i+j-2*((i & j)&1))%8)
def neg(i):
    return (-i+2*(i&1))%8
def shift(v,j):
    return tuple(v[add(i,neg(j))] for i in n)

def determinant(rows):
    """Fraction-free elimination."""
    a = [list(x) for x in rows]
    u = s = 1
    for i in range(len(a)-1):
        if not a[i][i]:
            j = next((j for j in range(i+1,len(a)) if a[j][i]),None)
            if j is None:
                return 0
            a[i],a[j] = a[j],a[i]
            s = -s
        for j in range(i+1,len(a)):
            for k in range(i+1,len(a)):
                a[j][k], rem = divmod(a[i][i]*a[j][k]-a[i][k]*a[j][i],u)
                assert rem == 0
        u = a[i][i]
    return s*a[-1][-1]

def fm(a,b):
    t = [0]*7
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            t[i+j] += u*v
    for i in (6,5,4):
        for j,v in enumerate((-1,-4,4,1)):
            t[i+j-4] += t[i]*v
    return tuple(t[:4])

def normal_data(d):
    x = (0,1,0,0)
    z = [x]
    for i in range(4):
        y = fm(z[-1],z[-1])
        z.append((y[0]-2,*y[1:]))
    assert z[-1] == x
    z = [z[0],z[3],z[2],z[1]]
    s = determinant(z)
    assert abs(s) == 1
    def coords(t):
        return tuple(s*determinant(z[:i]+[t]+z[i+1:]) for i in range(4))
    assert coords((1,0,0,0)) == (1,1,1,1)
    M = []
    # Z_0=(1+sqrt(d))/2, Z_1=1-Z_0, Z_j^2=Z_j+(d-1)/4
    for i in n:
        a = []
        for j in n:
            r = coords(fm(z[i//2],z[j//2]))
            m = (d-1)//4
            a.append(tuple(r[k//2]*((m+int((i^k)%2==0)) if (i^j)%2==0 else -m)
                           for k in n))
        M.append(a)
    for i,j in product(n,repeat=2):
        assert M[i][j] == shift(M[0][add(neg(i),j)],i)
    gram = [[sum(v) for v in row] for row in M]
    assert determinant(gram) == 3**4 * 5**6 * d**4
    return M,gram,z

def matrix(v,M):
    return [[sum(v[i]*M[i][j][k] for i in n) for k in n] for j in n]
def mul(v,w,M):
    z = [0]*8
    for i,a in enumerate(v):
        if a:
            for j,b in enumerate(w):
                if b:
                    for k,x in enumerate(M[i][j]):
                        z[k] += a*b*x
    return tuple(z)
def power(v,t,M):
    a = one
    while t:
        if t&1:
            a = mul(a,v,M)
        t //= 2
        if t:
            v = mul(v,v,M)
    return a
def integral_norm(v,m,M):
    """Characteristic polynomial of v/m via Newton identities."""
    a, c, traces = one,[1],[0]
    den = 1
    for k in range(1,9):
        a = mul(a,v,M)
        den *= m
        tr,r = divmod(sum(a),den)
        assert not r
        traces.append(tr)
        u,r = divmod(-sum(c[j]*traces[k-j] for j in range(k)),k)
        assert not r
        c.append(u)
    return c[8]

# Each pair is (denominator, numerator in the normal basis).
def coeff(d):
    z = [ (1,(-1,)*8) ]
    s = -1 if d==21 else 1
    z.extend([(1,tuple(s*a for a in (0,0,1,1,0,0,2,2))),
              (1,tuple(s*a for a in (1,1,1,1,2,2,1,1))),
              (3,tuple(s*a for a in (0,0,1,-1,0,0,2,-2)))])
    if d==21:
        z.extend([(1,(0,0,1,1,0,0,1,1)),
                  (1,(-1,-1,-1,-1,0,0,-1,-1)),
                  (1,(1,1,1,1,1,1,0,0)),
                  (3,(0,0,-1,-2,0,0,-2,-4)),
                  (3,(-4,-5,-2,-4,-5,-7,-1,-2)),
                  (3,(3,3,4,2,0,0,2,1)),
                  (3,(3,3,2,4,0,0,4,5))])
    else:
        z.extend([(1,(1,1,0,0,1,1,0,0)),
                  (1,(0,0,-1,-1,-1,-1,-1,-1)),
                  (1,(-1,-1,0,0,-1,-1,-1,-1)),
                  (3,(0,0,2,1,3,3,4,2)),
                  (3,(5,7,1,2,4,5,2,4)),
                  (3,(-2,-1,-2,-1,-4,-2,-7,-5)),
                  (3,(7,5,2,1,2,1,4,2))])
    return z

def verify_units(d,C,M,z):
    for j,(m,v) in enumerate(C):
        if 1<=j<=3:
            p,r = [(3,2),(5,4),(d//3,2)][j-1]
            assert integral_norm(v,m,M)==p**(8//r)
            assert integral_norm(power(v,r,M),p*m**r,M)==1
        else:
            assert integral_norm(v,m,M)==1
    # Test the eight unit classes by reduction at degree-one primes.
    span = {0}
    for p in range(13,1000,2):
        if any(p%j==0 for j in range(2,isqrt(p)+1)):
            continue
        X = [x for x in range(p) if (x**4-x**3-4*x*x+4*x+1)%p==0]
        Y = [y for y in range(p) if (y*y-y-(d-1)//4)%p==0]
        for x,y in product(X,Y):
            u = [sum(c*x**j for j,c in enumerate(a)) for a in z]
            phi = [u[i//2]*(1-y if i%2 else y) for i in n]
            mask = 0
            for j,(m,v) in enumerate(C[:1]+C[4:]):
                a = sum(a*b for a,b in zip(phi,v))*pow(m,-1,p)%p
                assert a
                mask |= int(pow(a,(p-1)//2,p)!=1)<<j
            span |= {x^mask for x in span}
        if len(span)==256:
            return
    raise AssertionError("unit classes")

def square_data(a,p):
    v = 0
    while a%p==0:
        a //= p
        v += 1
    return v%2, int(pow(a,(p-1)//2,p)!=1)
def hasse_ok(minors,p):
    # Successive ratios give the diagonal. Work in square classes.
    v,l,s = 0,0,0
    for a in minors:
        w,r = square_data(a,p)
        s ^= (v*(w^v)*((p-1)//2) + v*(r^l)+l*(w^v))&1
        v,l = w,r
    return not s

def at_three(v,M):
    """20th power of the sigma ratio in the residue field."""
    u = shift(v,2)
    b = determinant(matrix(v,M))
    for i in range(1,8):
        u = mul(u,shift(v,i),M)
    assert integral_norm(u,b,M)==1
    t,r = divmod(sum(power(u,20,M)),b**20)
    assert not r and t%3
    return -1 if (t+8)%3==0 else 1

def classes(d,M,G,z):
    C = coeff(d)
    verify_units(d,C,M,z)
    signs = [at_three(v,M) if d==21 else 1 for m,v in C]
    # Scalars are immaterial throughout. The numerator has the same signs.
    allc = [(one,1)]
    for j,(m,v) in enumerate(C):
        t = list(allc)
        for _ in range(3 if j==2 else 1):
            t = [(mul(a,v,M),b*signs[j]) for a,b in t]
            allc.extend(t)
    out = []
    for v,sgn in allc:
        if sum(v)<=0:
            continue
        h = [sum(a*b for a,b in zip(row,v)) for row in G]
        a = [[sum(x*y for x,y in zip(M[i][j],h)) for j in n] for i in n]
        minors = []
        for i in range(1,9):
            u = determinant([r[:i] for r in a[:i]])
            if u<=0:
                break
            minors.append(u)
        if len(minors)!=8:
            continue
        assert isqrt(minors[7])**2==minors[7]
        if all(hasse_ok(minors,p) for p in (3,5,d//3)):
            out.append((v,sgn))
    assert len(out)=={21:20,33:48}[d]
    def local(v,k):
        a = one
        for _ in range(k):
            a = tuple(x%32 for x in mul(a,v,M))
        return tuple(x*pow(a[0],-1,32)%32 for x in a)
    return [(local(v,15),s) for v,s in out], [local(v,30) for m,v in C[4:]]

# Conjugate representatives chi, xi, xi chi, xi^2, xi^2 chi.
def modes(d):
    if d==21:
        return ((21,-1,None),(15,-1j,None),(35,1j,1j),
                (5,-1,-1),(105,1,None))
    return ((33,1,None),(15,-1j,None),(55,-1j,-1j),
            (5,-1,-1),(165,-1,None))

def norm2(z):
    return z[0]**2+z[1]**2
def plus(x,y):
    return (x[0]+y[0],x[1]+y[1])
def scale(a,x):
    return (a*x[0],a*x[1])
def phase(t,x):
    # t is +1, -1, i or -i.
    a,b=int(t.real),int(t.imag)
    return (a*x[0]-b*x[1],a*x[1]+b*x[0])

def ceilroot(a,scale):
    n,m=a.numerator*scale**2,a.denominator
    b=isqrt(n//m)
    return b+int(b*b*m<n)
def floor(a):
    return a.numerator//a.denominator

def costs(j,mode,A,B,c,residue=False,scale0=10**10):
    d,t,u=mode
    f=2 if j in (1,2) else 1
    def cap(v):
        x=plus(scale(v,A),phase(t,B))
        z=(c*v,F(0))
        if u is None:
            return max(norm2(x),F(9,4)*norm2(z))
        z=phase(u,z)
        if residue and j==3:
            return norm2(plus(x,z))
        return max(norm2(plus(x,z)),norm2(plus(scale(F(-1,3),x),z)))
    return tuple(ceilroot(z*f*f/d,scale0) for z in
                 (cap(F(1)),cap(F(-1,2)),norm2(B)))

def caps(d):
    prec = 10**10
    initial = [(25,0),(18,0),(15,10),(21,0),(19,3),(11,0),(7,15)]
    u = initial + [p for p in product(range(51),range(21)) if p not in initial]
    for b,c in u:
        a,b,c=F(50-b,50),F(b,50),F(c,40)
        base=-6*floor((1-c/7-F(1,10**9))*prec)
        x,y=[],[]
        for j,m in enumerate(modes(d)):
            s,t,w = costs(j,m,(a,0),(b,0),c)
            base+=s+2*t+3*w
            x.append(4*s-4*t)
            y.append(s+2*t-3*w)
        yield (base,*x,*y)

def initial(d):
    M,G,z=normal_data(d)
    C,U=classes(d,M,G,z)
    H=list(caps(d))
    yield (d,len(C),len(H))
    for a in M:
        yield from a
    for v,t in C:
        yield (*v,t)
    yield from U
    yield from H

def input_data():
    return ''.join(' '.join(map(str,row))+'\n'
                   for d in (21,33) for row in initial(d))

# The endpoints of the interval and all multipliers have denominator 1000.
# Rows are a,b,x,y,t,r_1,...,r_7 for the energy lower bound.
planes = {21:[
 (115,143,17288,9869,10204,1350,1121,550,750,1250,800,1700),
 (115,143,18981,12487,10204,1150,700,650,600,850,1450,2200),
 (115,143,17787,11021,10204,1300,700,600,850,950,1200,1890),
 (115,129,28717,17063,14534,1268,1050,550,850,1250,750,1800),
 (115,129,23730,7462,14534,1100,1300,800,500,750,1050,1750),
 (115,129,36205,16912,14534,950,1350,700,700,600,1150,1700),
 (129,143,2697,4758,383,1250,1050,500,847,1300,800,1741),
 (129,143,3701,3834,1434,850,1300,750,700,650,1183,1650)],
 33:[
 (115,143,20884,7594,10152,978,700,1300,550,750,1900,1050),
 (115,143,17848,11145,10204,1000,650,1050,550,700,2150,1300),
 (115,143,45125,23810,10204,950,450,1000,750,950,2200,1150)]}

def fourier(j,A):
    # Columns i=1,...,7 are read in inverse order of group elements.
    a,b=F(0),F(0)
    for i,w in enumerate(A,1):
        v=phase((1,1j,-1,-1j)[((j//2)*(i//2))%4],
                ((-1 if i&j&1 else 1)*w,F(0)))
        a+=v[0]
        b+=v[1]
    return a,b

def linear(d,x,y,t,A,B):
    """The output is an affine lower bound up to the negligible error."""
    row=[(sum(A)+sum(B)+x+y+t)/8]
    prec=10**10
    for j,m in enumerate(modes(d)):
        a=plus((x,0),fourier(j+1,A))
        b=plus((y,0),fourier(j+1,B))
        row.extend(F(-z,8*prec) for z in costs(j,m,a,b,t,d==21,prec))
    return tuple(row)
def mode_weights(e,v):
    Q=2**(e-2)
    a=[F(1)]
    for x,y in zip(v[:5],v[5:]):
        a.extend((F(Q+y+4*x,6*Q),F(Q+y-2*x,3*Q),F(Q-y,2*Q)))
    assert min(a)>=0
    return tuple(a)
def bound(row,w):
    return sum(a*b for a,b in zip(row,w))-F(1,10**9)
def upper(z):
    r=z*(1-6*z)
    b=isqrt(r.numerator*10**20//r.denominator)
    return 7-30*z-12*F(b,10**10)

def energy(d,spectra):
    zero=(0,)*7
    x,y=(F(3,2),F(1,2)) if d==21 else (F(2),F(3,4))
    z=linear(d,x,y,F(1),zero,zero)
    z1=linear(d,F(31,4),F(19,4),F(1),zero,zero)
    mixed=[]
    for i in range(7):
        v=I[i][:7]
        mixed.append([[linear(d,F(a,2),F(b,2),F(0),A,B)
                       for a in range(3) for b in range(3-a)]
                      for A,B in ((v,zero),(zero,v),(zero,tuple(-c for c in v)))])
    pure=[]
    for p in planes[d]:
        a,b,x,y,t,*r=(F(u,1000) for u in p)
        u=linear(d,x,y,t,[-s*s for s in r],[2*s for s in r])
        h=max(t*z+upper(z) for z in (a,b))
        pure.append((a,b,u,h))
    worst=F(0)
    for w in spectra:
        assert max(bound(z,w),bound(z1,w))>F(116,1000)
        # Mixed signs. Upper bound the contribution of each position.
        s=F(0)
        for group in mixed:
            p,yp,yn=[max(bound(u,w) for u in g) for g in group]
            assert p>0
            s+=max(yp**2,yn**2)/p
        worst=max(worst,s)
        assert s<F(16,5)
        # Pure signs. Check both halves including their common endpoint.
        for a,b in ((115,129),(129,143)):
            assert any(u<=F(a,1000) and F(b,1000)<=v and
                       bound(h,w)>m+F(1,10**6) for u,v,h,m in pure)
    print('d =',d,'spectra',len(spectra),'energy below',
          F(floor(1000*worst)+1,1000))

def verify(text):
    rows={21:[],33:[]}
    profile=[]
    lines=text.splitlines()
    assert lines.pop()=='done'
    for line in lines:
        tag,*r=line.split()
        d,e,*v=map(int,r)
        if tag=='row':
            print(line)
            profile.append((d,e,v[-1]))
        else:
            assert tag=='test' and len(v)==10
            rows[d].append(mode_weights(e,v))
    assert profile==[(21,4,7),(21,5,35),(21,6,0),(33,4,1),
                     (33,5,5),(33,6,49),(33,7,4)]
    for d,W in rows.items():
        assert len(W)==sum(n for a,e,n in profile if a==d)
        energy(d,W)
    print('Both profiles excluded.')


def run():
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'oct105165'
        src=Path(__file__).resolve().with_suffix('.cc')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                        str(src),'-o',str(exe)],check=True)
        output=subprocess.run([str(exe)],text=True,input=input_data(),
                              stdout=subprocess.PIPE,check=True).stdout
        verify(output)


if __name__=='__main__':
    run()
