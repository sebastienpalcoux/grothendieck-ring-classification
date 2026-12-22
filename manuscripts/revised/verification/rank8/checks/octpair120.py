"""Exact arithmetic for the two octic fields of conductor 120
containing the real quartic field of conductor 15.

Running python3 octpair120.py builds octpair120.cc with C++17.
To supply your own executable, keep assertions enabled and run
  python3 octpair120.py ./octpair120
with octpair120.txt beside this script.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod
from pathlib import Path
import subprocess
import sys
import os
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit('This verification uses assertions.')

n = range(8)
I = tuple(tuple(int(i==j) for i in n) for j in n)
one = (1,)*4+(0,)*4

def shift(v,j):
    return tuple(v[(i&4)+(i-j//2)%4]*(-1 if i>=4 and j&1 else 1) for i in n)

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
    for i in n:
        a = []
        for j in n:
            r = coords(fm(z[i%4],z[j%4]))
            f = d if i>=4 and j>=4 else 1
            a.append(tuple(f*r[k%4] if (i^j^k)<4 else 0 for k in n))
        M.append(a)
    gram = [[sum(v[:4]) for v in row] for row in M]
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
        tr,r = divmod(2*sum(a[:4]),den)
        assert not r
        traces.append(tr)
        u,r = divmod(-sum(c[j]*traces[k-j] for j in range(k)),k)
        assert not r
        c.append(u)
    return c[8]

# Each pair is (denominator, numerator in the normal basis).
def coeff(d):
    if d==2:
        return [
            (1,(-1, -1, -1, -1, 0, 0, 0, 0)),
            (1,(0, 0, 0, 0, 1, 1, 1, 1)),
            (1,(2, 1, 1, 2, 0, 0, 0, 0)),
            (1,(2, 1, 1, 1, 0, 0, 0, 0)),
            (1,(1, 0, 1, 0, 0, 0, 0, 0)),
            (1,(-1, -1, -1, 0, 0, 0, 0, 0)),
            (1,(1, 1, 0, 1, 0, 0, 0, 0)),
            (1,(1, 1, 1, 1, -1, -1, -1, -1)),
            (1,(-1, 0, -1, 0, 1, 1, 1, 1)),
            (1,(2, 2, 2, 1, -1, -1, -1, 0)),
            (1,(1, 1, 0, 0, 0, 1, 0, 1)),
        ]
    if d==6:
        return [
            (1,(-1, -1, -1, -1, 0, 0, 0, 0)),
            (3,(0, 0, 0, 0, 0, 1, 0, 2)),
            (1,(2, 1, 1, 2, 0, 0, 0, 0)),
            (1,(-1, -1, -2, -1, 0, 0, 0, 0)),
            (1,(0, -1, 0, -1, 0, 0, 0, 0)),
            (1,(1, 1, 1, 0, 0, 0, 0, 0)),
            (1,(-1, -1, 0, -1, 0, 0, 0, 0)),
            (3,(3, 3, 3, 0, -1, 0, -2, 0)),
            (3,(-3, -3, -3, -6, 1, 1, 2, 2)),
            (3,(6, 3, 3, 3, -2, -1, -1, -2)),
            (3,(3, 3, 6, 6, 1, 1, 2, 2)),
        ]

def verify_units(d,C,M,z):
    for j,(m,v) in enumerate(C):
        if 1<=j<=3:
            p,r = [(2,2),(3,2),(5,4)][j-1]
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
        Y = [y for y in range(p) if (y*y-d)%p==0]
        for x,y in product(X,Y):
            u = [sum(c*x**j for j,c in enumerate(a)) for a in z]
            phi = [u[i%4]*(1 if i<4 else y) for i in n]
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

def ratio_square(v,g,M):
    """Square of g(v)/v reduced at three, d=2."""
    u = shift(v,g)
    b = determinant(matrix(v,M))
    for i in range(1,8):
        u = mul(u,shift(v,i),M)
    X = []
    for a in u:
        f = F(a,b)
        X.append(f.numerator*pow(f.denominator,-1,3)%3)
    # Cube to remove the nilpotent radical. The resulting test
    # recognizes +1 and -1 in both residue fields simultaneously.
    x = tuple(t%3 for t in power(X,6,M))
    return 1 if x==one else -1 if x==tuple(2*t for t in one) else 0

def classes(d,M,G,z):
    C = coeff(d)
    verify_units(d,C,M,z)
    # Scalar factors of positive sign are immaterial.
    allc = [(one,0)]
    for j,(m,v) in enumerate(C):
        a = allc.copy()
        for t in range(3 if j==3 else 1):
            a = [(mul(u,v,M),b|int(j==1)) for u,b in a]
            allc.extend(a)
    def local(v,k):
        a = one
        for _ in range(k):
            a = tuple(x%16 for x in mul(a,v,M))
        return tuple(x*pow(a[0],-1,16)%16 for x in a)
    out = []
    for v,j in allc:
        if sum(v[:4])<=0:
            continue
        h = [sum(a*b for a,b in zip(row,v)) for row in G]
        a = [[sum(x*y for x,y in zip(M[i][k],h)) for k in n] for i in n]
        minors = []
        for k in range(1,9):
            u = determinant([r[:k] for r in a[:k]])
            if u<=0:
                break
            minors.append(u)
        if len(minors)!=8:
            continue
        assert isqrt(minors[7])**2==minors[7]
        if not all(hasse_ok(minors,p) for p in (3,5)):
            continue
        # Sign bits 0,1 record U_tau^2 and U_(sigma tau)^2.
        # The extra flag 4 allows no assertion at three.
        mask = 4
        if d==2 and j:
            r,s = (ratio_square(v,g,M) for g in (1,3))
            if r and s:
                mask = int(r<0)+2*int(s<0)
        if j:
            assert all(x%d==0 for x in v[:4])
            v = v[4:]+tuple(x//d for x in v[:4])
        out.append((j,mask,local(v,15)))
    assert len(out)==20
    units = []
    for m,v in C[4:]:
        mask = 0
        if d==2:
            r,s = (ratio_square(mul(v,v,M),g,M) for g in (1,3))
            assert r and s==1
            mask = int(r<0)
        units.append((mask,local(v,30)))
    return out,units

S = 10**10
Z = F(0)
def root(x):
    assert x>=0
    p = isqrt(x.numerator*S*S//x.denominator)
    return p+int(p*p*x.denominator<x.numerator*S*S)

def realcost(x,d):
    if x>=0:
        return root(x*x/d)
    u = x*x/d
    return -isqrt(u.numerator*S*S//u.denominator)

def harmonic(x,a,j):
    u,v = x,Z
    for i,y in enumerate(a,1):
        t = y*(-1 if j&i&1 else 1)
        k = (i//2*(j//2))%4
        if k==0: u += t
        if k==1: v += t
        if k==2: u -= t
        if k==3: v -= t
    return u,v

def norm(u,v):
    return u*u+v*v

def plane(d,x,y,t,h=Z,a=(),b=(),flag=0,lag=(Z,Z)):
    """Upper cost minus constant, multiplied by 6*S.
    Arguments in the order 1,t15,t5,a1,b1,a3,b3,a5,b5,
    r15,r5,v15,v5,X1,Y1. The lower bound is -cost/(48*S).
    Flags 1,2,3 use separation at three on modes 1,4,5.
    """
    c = t+h
    l = [0]*15
    u = -6*S*(x+y+t-h/7+sum(a)+sum(b))
    l[0] = -(-u.numerator//u.denominator)
    for i in (2,4):
        r = i//2
        p,q = harmonic(x,a,i)
        v,w = harmonic(y,b,i)
        def R(j):
            if i==2:
                return root(max(norm(j*p+w,j*q-v),F(9,4)*(j*c)**2)*4/15)
            A = j*p-v
            if flag==3:
                return max(realcost(abs(A-j*c),5)-int(S*lag[0]),
                           realcost(abs(-A/3-j*c),5)-int(S*lag[1]),
                           realcost(abs(j*c/2),5))
            q1 = (A-j*c)**2
            q2 = (-A/3-j*c)**2
            return root((q1 if flag==2 else max(q1,q2))/5)
        g,k = R(F(1)),R(F(-1,2))
        z = root(norm(v,w)*(F(4,15) if i==2 else F(1,5)))
        l[r] = 2*g+4*k+6*z
        l[8+r] = 4*(g-k)
        l[10+r] = -6*z
    # Ramified modes.
    for i,C in zip((1,3,5),((8,120,40) if d==2 else (24,40,120))):
        a0,a1 = harmonic(x,a,i)
        b0,b1 = harmonic(y,b,i)
        if C%3==0:
            f = 2 if i==3 else 1
            l[2+i] = 6*root(f*f*max(norm(a0,a1),F(9,4)*c*c)/C)
            l[3+i] = 6*root(4*f*f*norm(b0,b1)/C)
        elif i==3:
            assert d==6 and C==40
            l[2+i] = 6*root(max(norm(a0,a1-c),norm(-a0/3,-a1/3-c))*4/C)
            l[3+i] = 6*root(16*norm(b0,b1)/C)
        else:
            assert d==2 and not a1 and not b1
            L = (*lag,Z) if flag==2 or i==1 and flag==3 else (Z,Z,Z)
            assert all((q*S).denominator==1 for q in L)
            pol = ((F(1),F(1)),(F(-1,3),F(1)),(Z,F(-1,2)))
            if i==1 and flag==1 or i==5 and flag==3:
                pol = pol[:1]
            def cost(sign,sec):
                R = []
                for k,(j,g) in enumerate(pol):
                    if i==1:
                        p = 2*j*b0 if sec else j*a0-g*c
                        R.append(realcost(max(-sign*p,sign*p/5),8)+int(S*L[k]))
                    else:
                        p = 2*j*b0 if sec else j*a0+g*c
                        R.append(realcost(abs(p),40)-int(S*L[k]))
                return max(R)
            if i==1:
                for b1 in (0,1):
                    g,k = cost(1,b1),cost(-1,b1)
                    l[3+b1] = 3*(g+k)
                    l[13+b1] = 3*(g-k)
            else:
                l[7],l[8] = 6*cost(1,0),6*cost(1,1)
            s = (max(L) if i==1 else -min(L))
            q = int(6*S*s)
            l[0] += q
            l[2+i] -= q
            l[3+i] -= q
    assert all(type(v)==int for v in l)
    return l

def cuts(d):
    # A small set suffices for the preliminary inexpensive tests.
    return [plane(d,1-F(b,40),F(b,40),Z,F(c,40))
            for b in range(0,33) for c in range(17)]

def field(d):
    M,G,z = normal_data(d)
    C,U = classes(d,M,G,z)
    L = cuts(d)
    yield f'{d} {len(C)} {len(L)}'
    for a in M:
        for v in a:
            yield ' '.join(map(str,v))
    for j,s,v in C:
        yield ' '.join(map(str,(j,s,*v)))
    for s,v in U:
        yield ' '.join(map(str,(s,*v)))
    for v in L:
        yield ' '.join(map(str,v))

def bound(row,z):
    return -F(sum(a*b for a,b in zip(row,z)),48*S*256)

def pure(d,lo):
    def rhs(u):
        # Lower rounding the square root bounds B from above.
        q = u*(1-6*u)
        return 7-30*u-12*F(isqrt(q.numerator*S*S//q.denominator),S)
    grid = [lo+(F(1,7)-lo)*j/16 for j in range(17)]
    rows = Path(__file__).with_suffix('.txt').read_text().splitlines()
    for line in rows:
        k,f,l,*v = map(int,line.split())
        if k!=d:
            continue
        x,y,t,u,w,*r = [F(a,10000) for a in v]
        assert f in (0,1,2,3) and l in (0,1) and len(r)==7
        assert all(abs(a)<=200 for a in (x,y,t,u,w,*r))
        assert not l or (not any(r) and t==1)
        assert not f or d==2
        assert f in (2,3) or (not u and not w)
        A,B = [-a*a for a in r],[2*a for a in r]
        L = plane(d,x,y,t,Z,A,B,f,(u,w))
        p = [t*z+(0 if l else rhs(z)) for z in grid]
        yield f,L,[max(p[i],p[i+1]) for i in range(16)]

def verify(d,spectra):
    lo = F(89 if d==2 else 113,1000)
    x,y = (F(2),F(1,2)) if d==2 else (F(3,2),F(3,4))
    lower = plane(d,x,y,F(1))
    tests = [(0,0,0),(3,1,0)]
    if d==2:
        tests.extend([(3,2,1),(2,0,0)])
    forms = []
    for i in range(7):
        for a,b in ((1,0),(0,1),(0,-1)):
            A,B = [F(a*r) for r in I[i][:7]],[F(b*r) for r in I[i][:7]]
            forms.append([plane(d,F(x,2),F(y,2),Z,F(h,2),A,B) for x,y,h in tests])
    proof = list(pure(d,lo))
    gap = F(1,10**6)
    high = Z
    for z,mask in spectra.items():
        assert bound(lower,z)>lo+gap
        L = [max(bound(m,z) for m in rows)-F(1,10**8) for rows in forms]
        upper = sum(min(L[i+1],L[i+2])**2 / max(F(1,200),L[i])
                    for i in range(0,21,3))
        high = max(high,upper)
        assert upper<F(7,2)
        # A mask bit s is a possible sign pair, 4 is unrestricted.
        # An unknown pair must be certified by unrestricted planes.
        remaining = [mask]*16
        for f,row,p in proof:
            if f==3 and not z[2]==z[12]==256:
                continue
            v = bound(row,z)
            for j in range(16):
                if v>p[j]+gap:
                    remaining[j] &= ~(1<<(4-f)) if f else 0
        assert not any(remaining),(d,z,mask,remaining)
    print(d,len(spectra),'cost vectors, mixed upper bound below',
          F((high*1000).__floor__()+1,1000),'pure planes',len(proof))

def check_output(lines):
    data = {2:{},6:{}}
    headers = []
    count = 0
    for line in lines:
        v = line.split()
        if v[0]=='*':
            assert not count
            d,j,e,B,T,N,G,P,count = map(int,v[1:])
            headers.append((d,j,e))
            print(line)
            continue
        k,f,*a = map(int,v)
        assert k==d and 1<=f<32 and len(a)==18
        count -= 1
        x,y,b = a[:5],a[5:10],a[10:]
        z = (256,*b,x[1],x[3],y[1],y[3],x[0] if d==2 else 0,y[0] if d==2 else 0)
        data[d][z] = data[d].get(z,0)|f
    assert not count
    assert headers==[(d,j,e) for d in (2,6) for j in (0,1)
                     for e in range(1+j,(7 if j else 5+int(d==6)))]
    for d in (2,6):
        verify(d,data[d])

def run(exe=None):
    if exe is None:
        with TemporaryDirectory() as tmp:
            exe=Path(tmp)/'octpair120'
            src=Path(__file__).resolve().with_suffix('.cc')
            subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                            str(src),'-o',str(exe)],check=True)
            return run(exe)
    inp = '\n'.join(line for d in (2,6) for line in field(d))+'\n'
    out = subprocess.run([str(Path(exe).resolve())],input=inp,
                         text=True,stdout=subprocess.PIPE,check=True)
    check_output(out.stdout.splitlines())


if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else None)
