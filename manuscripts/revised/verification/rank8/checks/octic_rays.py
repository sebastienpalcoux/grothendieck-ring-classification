"""Positive octic d-numbers of trace-one reciprocal.

The bound HEIGHT is a bit bound on the largest conjugate. The units
and the linear forms enclosing the logarithms come from octic_units.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt, prod, lcm

from octic import R, up, fields, estimates, power, orders, ids, quadratic_lower
from octic_units import BITS, S, I, basis, lattice, ilog, expdiff
from quartic_field import reduce_basis

HEIGHT = 1024
B = 8 << 48
ERR = up(B,10**6)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def inverse(A):
    n = len(A)
    T = [[Q(x) for x in r]+[Q(i==j) for j in range(n)]
         for i,r in enumerate(A)]
    for i in range(n):
        k = next(j for j in range(i,n) if T[j][i])
        T[i],T[k] = T[k],T[i]
        T[i] = [x/T[i][i] for x in T[i]]
        for k in range(n):
            if k!=i and T[k][i]:
                T[k] = [x-T[k][i]*y for x,y in zip(T[k],T[i])]
    return [r[n:] for r in T]


def logmatrix(w,E):
    L = [[ilog(x)[0] for x in row] for row in E]
    A = [tuple(j*(x-y) for j,x,y in zip(w,L[0],row)) for row in L[1:]]
    assert max(sum(abs(x)*B for x in row) for row in inverse(A))<=10
    assert 11*HEIGHT*56<ERR
    return A


def logbound(x):
    return ilog(x)[1]*8


def constraints(n,ds,h,tail):
    cap = up(R,1<<20)
    m = []
    for j in range(1,8):
        y = max((max(base,quadratic_lower(b,c,t-a*cap)) if tail else base
                 for t,a,b,c,base in estimates(n,ds,j)),default=0)
        m.append(max(y,j*m[-1]//(j-1) if j>1 else 0))
    assert (1<<16)*m[1]>2*R
    m.append(R)
    high = HEIGHT if tail else 20
    if h:
        high = min(high,(h*h*prod(d for d,t in ds)).bit_length())
    if m[0]:
        high = min(high,up(logbound(I(R)/m[0]),B))
    # Bounds on the decreasing nonprincipal logarithms.
    top = [logbound(I(j*R)/m[j-1]) for j in range(2,9)]
    if tail:
        top = [min(t,logbound(I((j-1)*R)/(m[j-1]-cap)))
               for j,t in enumerate(top,2)]
    low = -logbound(I(R-m[-2])/R)
    assert all(t>=low for t in top)
    v = max(7*dot(x,x)-sum(x)**2 for x in
            product(*[(low-ERR,t+ERR) for t in top]))
    return m,high,low,top,up(v,7*B*B)


def points(L,A,high,V):
    """LLL followed by enumeration using integer Gram-Schmidt bounds."""
    @lru_cache(None)
    def lin(x):
        return tuple(dot(row,x) for row in A)

    h = high+1
    def form(x,y):
        a,b = lin(x),lin(y)
        z = sum(a)*sum(b)
        return Q(42*h*h*(7*dot(a,b)-z)+V*z)
    radius = 7*49*h*h*B*B*V
    QF = reduce_basis(L,form)
    # Drop each summand of the rescaled quadratic form to the next
    # lower integer. This costs at most one unit of radius per level.
    r0 = 1<<64
    mu = []
    for i,row in enumerate(QF):
        d = lcm(*(r[i].denominator for r in QF[i+1:]))
        s = Q(row[i]*r0,radius*d*d)
        mu.append((d,s.numerator,s.denominator,
                   [(j,int(QF[j][i]*d)) for j in range(i+1,7)]))
    mat = [lin(v) for v in L]
    x = [0]*7

    def recurse(i,remaining,t):
        d,a,b,pairs = mu[i]
        drift = sum(w*x[j] for j,w in pairs)
        r = isqrt(((remaining+1)*b-1)//a)
        lo,hi = up(-drift-r,d),(r-drift)//d
        # Choose one of +/- when the last direction is known.
        if not any(x[i+1:]):
            lo = max(0,lo)
        row = mat[i]
        for z in range(lo,hi+1):
            x[i] = z
            u = tuple(y+z*l for y,l in zip(t,row)) if z else t
            if i:
                yield from recurse(i-1,remaining-a*(z*d+drift)**2//b,u)
            elif min(u)>=-ERR:
                yield u,x
            elif max(u)<=ERR:
                yield tuple(-w for w in u),[-z for z in x]
    yield from recurse(6,r0,(0,)*7)



@lru_cache(None)
def grid():
    # 2^(j/8192), with error at most two in the last place.
    k = I(2)
    for _ in range(13):
        k = k.sqrt()
    a = I(1)
    table = []
    for j in range(8192):
        x = a.lo>>(BITS-32)
        assert a.hi<=(x+2)<<(BITS-32)
        table.append(x)
        a = a*k
    return table


@lru_cache(None)
def rows(n,ds):
    group = ids(n)
    f = 1<<20
    r = isqrt(f*f//2)
    c = (f,r,0,-r,-f,-r,0,r)
    a = []
    for k,((d,t),g) in enumerate(zip(ds,group[1:]),1):
        phases = [power(n,g,h) for h in group]
        if phases[1:] in [[(-power(n,y,h))%8 for h in group[1:]]
                          for y in group[1:k]]:
            continue
        x = [c[i] for i in phases]
        z = [c[(i-2)%8] for i in phases]
        a.append((d,x,z if any(z) else []))
    return sorted(a,reverse=True)


def coarse(u,largest,m,tab,F):
    # Each of the relative weights at precision 32 is within 2^20
    # of the tabulated lower grid value, including the log error.
    vals = []
    for a in (0,)+u:
        k = (a-largest)>>(51-13)
        vals.append(tab[k%8192]>>(-(k//8192)))
    t = sum(vals)
    if R*sum(max(0,v-(1<<20))**2 for v in vals)>m*(t+(8<<20))**2:
        return False
    den = ((t+(8<<20))<<20)**2
    for d,x,z in F:
        # Allow one unit per trigonometric coefficient plus 2^20 per weight.
        r = max(0,abs(dot(vals,x))-(9<<40))
        s = max(0,abs(dot(vals,z))-(9<<40)) if z else 0
        if d*(r*r+s*s)>(4 if d%2==0 else 1)*den:
            return False
    return True


def normalized(lo,hi,offset):
    assert lo>0
    k = lo.bit_length()-BITS
    if k>0:
        return lo>>k,up(hi,1<<k),offset+k
    return lo<<(-k),hi<<(-k),offset+k


def mul(a,b):
    return normalized(a[0]*b[0],a[1]*b[1],a[2]+b[2])


def powers(row):
    roots = [x.sqrt().sqrt() for x in row]

    @lru_cache(None)
    def entry(i,n):
        if n==0:
            return S,S,-BITS
        if n in (1,-1):
            z = roots[i] if n==1 else I(1)/roots[i]
            return normalized(z.lo,z.hi,-BITS)
        k = n//2
        return mul(entry(i,k),entry(i,n-k))
    return entry


def weight(b,table):
    v = S,S,-BITS
    for i,n in enumerate(b):
        if n:
            v = mul(v,table(i,n))
    l,h,k = v
    shift = k+HEIGHT+64
    if shift>=0:
        return l<<shift,h<<shift
    return l>>(-shift),up(h,1<<(-shift))


@lru_cache(None)
def actions(n):
    g = ids(n)
    return [[g.index(tuple((i+j)%s for i,j,s in zip(x,y,orders(n))))
             for x in g] for y in g[1:]]


def moments(n,w,action,table,v,delta,even=True):
    one = 1<<(HEIGHT+64)
    T = [(one,one)]+[weight(expdiff(w,action,g,v),table) for g in range(1,8)]
    a,b = zip(*T)
    x,y = sum(a),sum(b)
    if x>one<<HEIGHT or any(t<one for t in b):
        return False
    for perm in actions(n):
        lo = sum(a[j]**2//t for j,t in zip(perm,b))
        hi = sum(up(b[j]**2,t) for j,t in zip(perm,a))
        if up(lo,y)>hi//x:
            return False
    l = up(x**8,delta*prod(b))
    h = y**8//(delta*prod(a))
    if l>h or isqrt(h)**2<l:
        return False
    if even and delta%2 and isqrt(h)%16 and l==h:
        return False
    assert isqrt(h)==isqrt(l)
    return isqrt(h)


def examine(n,ds,h,even=True):
    w,E,action = basis(n,ds)
    A = logmatrix(w,E)
    L = lattice(n,w,E,action)
    tab = grid()
    F = rows(n,ds)
    # Parseval bound on the squared weights.
    mom = up(R+sum(up(R*(1 if d%2 else 4),d) for d,t in ds),8)
    count = passed = test = 0
    table = powers(E[0])
    left = set()
    for tail in (False,True):
        m,high,low,top,V = constraints(n,ds,h,tail)
        if tail and high<20:
            continue
        LL = L.copy()
        for u,x in points(LL,A,high,V):
            count += 1
            t = sorted(u)
            if t[-1]+low>high*B+ERR or any(a+b+2*ERR<t[-1]+low for a,b in zip(t,top)):
                continue
            passed += 1
            if not coarse(u,max(0,t[-1]),mom,tab,F):
                continue
            v = tuple(dot(row,x) for row in zip(*LL))
            test += 1
            z = moments(n,w,action,table,v,prod(d for d,t in ds),even)
            if z:
                left.add((v,z))
    return count,passed,test,sorted(left)


def run():
    from octic_match import match
    totals = [0,0,0,0,0]
    for n,ds,h,k in fields():
        if n==8 and ds[0][0]==96:
            assert h==2
            continue
        a,b,c,left = examine(n,ds,h)
        paired = [(v,r) for v,z in left for r in match(n,ds,v,z)]
        totals = [x+y for x,y in zip(totals,(a,b,c,len(left),len(paired)))]
        print("Octic rays",n,tuple(d for d,t in ds[:4]),a,b,c,len(left),paired)
        if n==8 and ds[0][0]==17:
            control = examine(n,ds,h,False)[-1]
            both = [(v,r) for v,z in control for r in match(n,ds,v,z,False)]
            print("Odd norm control at 17",both)
            assert both==[((1,1,0,1,0,0,0),((1,1,0,1,0,0,0),1))]
    print("Octic totals",*totals)
    assert totals[-1]==0


if __name__=='__main__':
    run()
