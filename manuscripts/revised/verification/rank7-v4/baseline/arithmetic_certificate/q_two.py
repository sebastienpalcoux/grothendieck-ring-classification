"""Two moving pairs in a positive quadratic center.
Run directly with Python >= 3.10 next to uniform_quadratic.py and
quadratic_two_descent.py. All ranges include every necessary parameter.
Rational radical bounds are rounded outwards.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from quadratic_two_descent import conductors
from uniform_quadratic import (
    ceil_ratio, fundamental, factors, square, squarefree_part as sf,
)

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

CAP = 100000
TAIL = 10000
SCALE = 10**10


def up(x):
    """A strict upper bound on sqrt(x)."""
    return Q(1+isqrt((x.numerator*SCALE**2)//x.denominator), SCALE)


def val(x, p=2):
    assert x
    if p == 2:
        return (x & -x).bit_length()-1
    j = 0
    while x % p == 0:
        x //= p
        j += 1
    return j


def symbol(d, p):
    if d % p == 0:
        return 0
    if p == 2:
        return 1 if d % 8 == 1 else -1
    return 1 if pow(d, (p-1)//2, p) == 1 else -1


@cache
def modes(c):
    if c % 2:
        b = -symbol(c, 2)
        return ((0, 1, 1), (2, b, 2), (4, b, 3))
    return ((2, 1, 2), (2, -1, 2))


@cache
def patterns(f, count):
    """(degree, quadratic discriminant or 1, static codegree)."""
    line = (1, 1, f)
    out = [(line,)*count]
    if count >= 2:
        for d in range(-f, f+1):
            if not fundamental(d) or (2*f) % d:
                continue
            if d < 0 and (f % d or not square(f//abs(d))):
                continue
            out.append(((2, d, f),)+(line,)*(count-2))
    if count == 3 and f not in (4, 5):
        # Permit a formal cubic field without imposing its conductor.
        out.append(((3, 1, f),))
    return out


def types(zs):
    for x in product(*(patterns(f, t) for f, t in Counter(zs).items())):
        yield sum(x, ())


def disc(fac):
    return prod(abs(d) for j, d, f in fac)


def static_options(c, zs, fac):
    if c == 5 and zs.count(5) >= 2 and (1,1,5) in fac:
        return False
    if (1,1,5) in fac and 5 in zs and any(f % 25 == 0 for f in zs):
        return False
    if c == 5 and (2,5,5) in fac and any(f % 25 == 0 for f in zs):
        return False
    # At inert primes a valuation-one rational line needs another
    # totally ramified factor, with integral reciprocal sum.
    for i, (j,d,x) in enumerate(fac):
        if j != 1:
            continue
        for p, a in factors(x):
            if a != 1 or symbol(c, p) != -1:
                continue
            if p == 2 and len(fac) < 3:
                continue
            ok = False
            for t, (l,e,y) in enumerate(fac):
                if i == t:
                    continue
                if l == 3:
                    ok = True
                if y % p or y % (p*p) == 0:
                    continue
                if l == 2 and symbol(e, p) == -1:
                    continue
                b = 2 if l == 2 and symbol(e, p) == 0 else 1
                if (b*x+y) % (p*p):
                    continue
                if x == 5 and y == 20 and l == 1:
                    continue
                if p == 2 and y > x and (y-x)**2 > 7*y*x*x:
                    continue
                ok = True
            if not ok:
                return False
    return True


def small_H(F):
    """The exceptional m=1,k=2 in K of discriminant five, D<370."""
    if F.c != 5:
        return
    for n in range(2, len(F.T)):
        if F.T[n] >= 370:
            break
        if n % 3 == 0:
            continue
        for kD in range(2, 370, 4):
            if kD % (2 * (1 if n % 2 else 5)):
                continue
            if kD*F.B[n]*F.C[n] >= 740:
                break
            # D=(1+u^n)/s with u^n>T_n-1.
            if F.T[n]*kD >= 370*F.C[n]:
                continue
            s = Q(F.C[n], kD)
            if s*s*F.rho[n]+Q(1,20) > Q(1,5):
                continue
            div = [a for a in range(4,kD+1) if kD % a == 0]
            for f in div:
                for g in div:
                    if f > g:
                        continue
                    rem = Q(1,2)-s-Q(1,f)-Q(1,g)
                    if rem.numerator != 1 or rem.denominator < g:
                        continue
                    h = rem.denominator
                    if kD % h:
                        continue
                    for fac in types((f,g,h)):
                        if square(disc(fac)*f*g*h*5*F.B[n]):
                            yield n,kD,(f,g,h),fac


def positive_options(fac):
    def range_b(j,d,f):
        if f % 2:
            return (j,)
        b = isqrt(min(7*j*f, j*f*f//2))
        return range(0,b+1,2)
    for w in product(*(range_b(*a) for a in fac)):
        if sum(Q(b*b,j*f) for b,(j,d,f) in zip(w,fac)) > 7:
            continue
        if 2*sum(Q(b*b,j*f*f) for b,(j,d,f) in zip(w,fac)) <= 1:
            yield w


def large_H():
    """H > 10^5. Record upper bounds for the static evaluations."""
    for F in conductors():
        c = F.c
        for f in range(4,7):
            for g in range(f,10):
                for h in range(g,300):
                    zs = f,g,h
                    r = 1-sum(Q(1,j) for j in zs)
                    if r*r > Q(2,c)+Q(16,CAP):
                        break
                    for fac in types(zs):
                        u = sf(f*g*h*disc(fac))
                        if u not in (1,F.b) or not static_options(c,zs,fac):
                            continue
                        if c == 8 and zs == (4,8,8):
                            continue
                        if c == 8 and zs == (5,5,10) and (2,5,5) in fac:
                            continue
                        # Entries can be bounded by absolute values for
                        # the one-sided test, including odd conductors.
                        for b in positive_options(fac):
                            if g == 4 and any(x for x,(_,_,j) in zip(b,fac)
                                              if j == 4):
                                continue
                            if c == 5 and zs == (4,5,5) and b[0]:
                                continue
                            if c == 5 and zs == (4,5,16) and b == (2,1,6):
                                continue
                            upper = sum(Q(x,j) for x,(_,_,j) in zip(b,fac))
                            p = Q(2,CAP)
                            if all(a*r+t-upper <= L*up(Q(2,c))+2*a*p+2*up(7*p)
                                   for a,t,L in modes(c)):
                                yield c,zs,fac,b


def statics(F):
    # The discriminant fixes the final squareclass once h>g.
    for f in range(4,14):
        for g in range(f,200):
            if 1-Q(1,f)-Q(2,g) > Q(39,50):
                break
            for fac in types((f,g)):
                for b in (1,F.b):
                    d = sf(disc(fac)*f*g*b)
                    for j in range(isqrt(g//d)+1,isqrt((TAIL-1)//d)+1):
                        h = d*j*j
                        yield (f,g,h),fac+((1,1,h),),b
            for fac in types((f,g,g)):
                b = sf(f*disc(fac))
                if b in (1,F.b):
                    yield (f,g,g),fac,b


@cache
def auxiliary(F,m,k):
    """y_H=(A+d sqrt(c)/B)/(2 k); w_H=Tr(H y_H^2)."""
    c,B,C = F.c,F.B[m],F.C[m]
    L = isqrt(B*(F.T[m]-2)//c)
    assert L*L*c == B*(F.T[m]-2)
    odd = (k*B) % 2
    if odd:
        options = [(C,-symbol(c,2)*L)]
    else:
        options = []
        b = isqrt(7*k*C)
        for A in range(-b,b+1):
            g = isqrt(4*B*(7*k*C-A*A)//c)
            for d in range(ceil_ratio(-g-L*A,C),(g-L*A)//C+1):
                options.append((A,d))
    out = []
    for A,d in options:
        # H y_H=(x+y sqrt(c))/4.
        x,y = A*B*C+c*L*d//B,L*A+C*d
        if x % 2 or y % 2 or (x-c*y) % 4:
            continue
        if not odd:
            if (x*x-c*y*y) % 32:
                continue
            if c % 2 and (x % 4 or y % 4 or (x-y) % 8):
                continue
        w = Q(4*B*A*A+c*y*y,4*k*B*C)
        if w <= 7:
            out.append((A,d,w,L))
    return tuple(out)


def max_statics(zs,fac):
    if zs[1] == 4:
        if zs[2] == 4:
            return Q(0)
        fac = ((1,1,zs[2]),)
    out = 0
    for j,d,f in fac:
        out += Q(j if f%2 else 2*(isqrt(min(7*j*f,j*f*f//2))//2), f)
    return min(out,up(Q(3,2)))


def coarse(F,zs,fac,b):
    """Generate the two bounded coordinates m,k by energy.
    b is the squarefree part of B_n B_m.
    """
    c,B,C,T = F.c,F.B,F.C,F.T
    r = 1-sum(Q(1,a) for a in zs)
    u,v = r.numerator,r.denominator
    cap = 10**7 if c == 5 and zs == (4,5,20) else CAP
    for m in range(1,len(T)):
        if T[m] >= cap or r*r*c > 1/F.rho[m]+1/F.rho[m+1]:
            break
        e = m%2 if b == 1 else 1-m%2
        if c == 5 and 5 in zs and e:
            continue
        step = F.step2[m]
        lo = step*(C[m]*v//(step*u)+1)
        hi = 2*cap//(B[m]*C[m])
        # Quick one-sided summed mode test with p <= 4/(k B_m C_m).
        if c%8 != 1:
            a,L = (4,3) if c%2 else (2,2)
            gap = a*r+1-max_statics(zs,fac)-L*up(Q(2,c))
            if gap > 0:
                def fails(w):
                    p = Q(4,w*B[m]*C[m])
                    return gap > 2*a*p and (gap-2*a*p)**2 > 28*p
                if fails(lo):
                    continue
                if hi >= lo and fails(hi):
                    low = lo
                    while hi > low+1:
                        mid = (low+hi)//2
                        if fails(mid):
                            hi = mid
                        else:
                            low = mid
                    hi = low
        # kD is divisible by M0 from the rational axes and conductor.
        M0 = lcm(*zs,F.step[e])
        unit = B[m]//gcd(B[e],B[m])
        a,d = F.rho[m].as_integer_ratio()
        i,j = F.rho[m+1].as_integer_ratio()
        # s=X/(kv), z=Y/(kv), with X+Y=ku.
        Y = v*C[m]
        for k in range(lo,hi+1,step):
            if (c,m,k) == (5,1,2):
                continue
            X = u*k-Y
            R = d*(k*v)**2-c*a*Y**2
            if c*d*i*X*X > R*j:
                if X >= Y:
                    break
                continue
            M = lcm(M0,k*unit)
            U = c*d*X*X-R
            if U*M*M > 4*c*d*(k*v)**2:
                if X >= Y and U > 4*c*d*v*v:
                    break
                continue
            if (c == 5 or (1,1,5) in fac) and 5 in zs and M % 25 == 0:
                continue
            if c % 8 == 5 and k % 2 and C[m]*(T[m]-2) > 6*k:
                continue
            if c == 5 and k%2 == 0 and m%3:
                if val(M) > val(k) or v % 2 == 0:
                    continue
                if zs[1] == 4 or zs[:2] == (4,5):
                    continue
            if c == 5 and (2,5,5) in fac:
                if Q(5*X+2*k*v,k*v).numerator % 5:
                    continue
            if c == 5 and 5 in zs and (k*v)//gcd(X,k*v) % 5:
                continue
            if c == 8 and zs[:2] == (4,5) and zs[2] > 5 and k % 5:
                continue
            yield m,k,e,M,Q(X,k*v)


def trace(T,n,M):
    x,y = 2,T
    for bit in bin(n)[2:]:
        if bit == '1':
            x,y = x*y-T,y*y-2
        else:
            x,y = x*x-2,x*y-T
        x %= M
        y %= M
    return x


@cache
def residues(T,p,t):
    """Possible n mod 24 if T_n == t mod p, p odd."""
    a = symbol(T*T-4,p)
    d = p-a if a else 2
    q = d//gcd(d,24)
    y = trace(t,q,p)
    return frozenset(i for i in range(24) if trace(T,q*i,p) == y)


def height(F,zs,m,k,e,M,s):
    """A lower bound for n, or None when all heights are impossible."""
    T = F.T
    assert m < 18 and (s*M).denominator == 1
    A = int(s*M)
    b = Q(F.f[m],k)
    v,w = b.denominator,s.denominator
    if w%v:
        return
    t = (2-int(w*b)*pow(s.numerator,-1,w)) % w
    if (t-T[m])%v:
        return
    allowed = set(range(e,24,2))
    for x,y in ((A,-2),(w,t)):
        for p,_ in factors(x):
            if p > 2:
                allowed &= residues(T[1],p,y%p)
                if not allowed:
                    return
    G = gcd(T[24]-2,T[25]-T[1])
    for n in range(m+1,42):
        if n%24 not in allowed:
            continue
        if zs[1] == 4 and T[1]%2 and n%3:
            continue
        if M%2 == 0 and F.c == 5 and n%3 and (k%2 or not m%3):
            continue
        if F.c == 5 and k%2 == 0 and m%3 and (
                val(F.C[n])+val(M) != val(A)+val(k)):
            continue
        # Each n >= 18 represents all n+24j. Smaller n are exact.
        g = 0 if n < 18 else G
        if (T[n]+2)%gcd(A*A*F.B[e],g) or (T[n]-t)%gcd(w,g):
            continue
        z = Q(F.C[m],k)
        if s*s*F.rho[n]+z*z*F.rho[m] <= Q(1,F.c):
            return n
        return


@cache
def stat_inner(a):
    j,d,f = a
    if f%2:
        return ((j,Q(j,f),0),)
    vals = []
    b = 2*(isqrt(min(j*f*f//2,7*j*f))//2)
    for t in range(-b,b+1,2):
        if j == 1 or d < 0:
            vals.append((t,Q(t*t,j*f),0))
        else:
            assert j == 2
            for u in range(isqrt((14*f-t*t)//d)+1):
                if (t-d*u)%2 == 0:
                    vals.append((t,Q(t*t+d*u*u,2*f),u))
    return vals


def stat_points(zs,fac):
    if zs == (4,4,4):
        if len(fac) == 3:
            yield (0,0,0),Q(1),Q(7),Q(0)
    elif zs[1] == 4:
        h = zs[2]
        for t,wh,u in stat_inner((1,1,h)):
            for size in (5,7):
                if size == 7 and len(fac) != 3:
                    continue
                # First two zeros mean projection to the invariant space.
                yield (0,0,t),1-Q(t,h),size-wh,Q(2*t*t,h*h)
    else:
        for vals in product(*map(stat_inner,fac)):
            b = tuple(x[0] for x in vals)
            w = 7-2*any(d<0 for _,d,_ in fac)-sum(x[1] for x in vals)
            q = 1-sum(Q(t,f) for t,(_,_,f) in zip(b,fac))
            wt = 2*sum(Q(t*t,j*f*f) for t,(j,_,f) in zip(b,fac))
            yield b,q,w,wt


def last(F,zs,fac,m,k,e,s,j):
    c,B = F.c,F.B[m]
    z = Q(F.C[m],k)
    pd = s/F.T[j]
    p = pd+z/F.T[m]
    for b,q,w,wt in stat_points(zs,fac):
        if c == 5 and zs == (4,5,5) and b[0]:
            continue
        if w < 0 or 2*wt+q*q > 2 or w*(s+z) < q*q:
            continue
        if any(a*(s+z)+sg*q > C*up(Q(2,c))+2*a*p+2*up(w*p)
               for a,sg,C in modes(c)):
            continue
        if c == 5 and m%3 and k%2 == 0 and q != s+z:
            continue
        for A,d,wh,L in auxiliary(F,m,k):
            qh = Q(A,k)
            qd = q-qh
            if wh > w or wt+qh*qh+qd*qd > 1:
                continue
            wd = w-wh
            v = wd*s-qd*qd
            if v < 0 or not square(v.numerator*v.denominator*F.B[e]*c):
                continue
            if dyadic(F,zs,fac,m,k,s,b,A,d,qd) and anti(F,s,j,m,k,qd,v,d,L):
                yield b,A,d,qd,v


def anti(F,s,j,m,k,qd,v,d,L,width=Q(0),radius=Q(0)):
    """Compressed operator in two directions, scaled by sqrt(c).
    The second diagonal is an integer times c/(k B_m).
    """
    c,B = F.c,F.B[m]
    g = Q(c,k*B)
    eps = 2*up(c*v/(F.T[j]+2)) if j else radius*up(Q(c))
    t0 = up(c*F.rho[j] if j else Q(c))-Q(1,SCALE)
    t1 = up(Q(c))
    for a,sg,C in ((1,0,1),*modes(c)):
        x = -(a*s+sg*qd)
        error = abs(sg)*eps+a*t1*width
        x0 = min(t0*x,t1*x)-error
        x1 = max(t0*x,t1*x)+error
        t = ((-a*L+sg*d)*g)**2
        if max(x0,-x1,0)**2+t > C*C:
            return False
        lo,hi = Q(-C),Q(C)
        if t:
            lo += t/(C+min(x1,C))
            hi -= t/(C-max(x0,-C))
        if -((-lo)//g) > hi//g:
            return False
    return True


def dyadic(F,zs,fac,m,k,s,b,A,d,qd):
    c,B = F.c,F.B[m]
    z = Q(F.C[m],k)
    qh = Q(A,k)
    if val(k*k*B) == val(c):
        if qh != z:
            return False
    if c == 12 and zs == (4,4,6):
        # v_2(N(D)) >= 4, while the partner of six must have 3.
        if qh != z+Q(1-b[2],6):
            return False
    if c != 5 or len(fac) != 3 or zs[1] == 4:
        return True
    # All three static rows are rational, with all seven simples
    # self-dual. If H is in the block of a rational even row,
    # its character must reduce to that row.
    def matches(f,t):
        if m != 3 or k != 8:
            return True
        # H row = phi (p + phi q). p,q are orthogonal of norm^2=8.
        # At m=3: A=q.nu-p.nu, d=3p.nu-q.nu.
        if (A+d)%2:
            return False
        P = (A+d)//2
        return all((8+f-2*(x-t))%8 == 0 for x in (P,P+A))
    entries = [(1,Q(1,f),Q(t,f),f,t) for t,f in zip(b,zs) if f%2 == 0]
    entries.append((2,s,qd,0,0))
    if k%2 == 0:
        entries.append((3,z,qh,0,0))
    def ok(block):
        if sum(x[1] for x in block).denominator%2 == 0:
            return False
        if sum(x[1]-x[2] for x in block):
            return False
        for X,Y in combinations(block,2):
            f,t = X[3:]
            h,u = Y[3:]
            if f and h and (f+h-2*(t-u))%8:
                return False
            if f and Y[0] == 3 and not matches(f,t):
                return False
        return True
    def test(rest):
        if not rest:
            return True
        for n in range(len(rest)):
            for idx in combinations(range(1,len(rest)),n):
                if ok([rest[0]]+[rest[i] for i in idx]) and test(
                        [rest[i] for i in range(1,len(rest)) if i not in idx]):
                    return True
        return False
    return test(entries)


def tail_parameters(F,f,g):
    # s belongs to [s0,s0+1/TAIL]; use the lower endpoint.
    r = 1-Q(1,f)-Q(1,g)-Q(1,TAIL)
    lim = Q(1,F.c)+Q(4,TAIL**2)
    for m in range(1,16):
        if F.T[m] > CAP or r*r > lim*(1+1/F.rho[m]):
            break
        C,B = F.C[m],F.B[m]
        k0 = F.step2[m]
        top = min(1600,2*CAP//(C*B),int(C/(r-up(lim))))
        for k in range(k0,top+1,k0):
            z = Q(C,k)
            s = r-z
            if s+Q(1,TAIL) <= 0 or (F.c,m,k) == (5,1,2):
                continue
            if max(0,s)**2+F.rho[m]*z*z > lim:
                if s >= z:
                    break
                continue
            assert s > Q(1,25)
            if k*B%2 and F.c%8 == 5 and F.f[m] > 6*k:
                continue
            yield m,k,s


def tail_values(fac):
    if fac[0][2] == fac[-1][2] == 4:
        yield (0,)*len(fac),Q(1),Q(7),Q(0)
        return
    for vals in product(*map(stat_inner,fac)):
        b = tuple(x[0] for x in vals)
        budget = 7-2*any(d<0 for _,d,_ in fac)-sum(x[1] for x in vals)
        mean = 1-sum(Q(t,f) for t,(_,_,f) in zip(b,fac))
        w = 2*sum(Q(t*t,j*f*f) for t,(j,_,f) in zip(b,fac))
        if w <= 1 and budget >= 0:
            yield b,mean,budget,w


def tail_candidates():
    eps = Q(1,TAIL)
    for F in conductors():
        c = F.c
        for f in range(4,14):
            for g in range(f,200):
                r = 1-Q(1,f)-Q(1,g)-eps
                if r > Q(39,50):
                    break
                for m,k,s in tail_parameters(F,f,g):
                    B = F.B[m]
                    z = Q(F.C[m],k)
                    p = 1/(s*TAIL**2-2/s)
                    w = p+Q(2,k*B*F.C[m])
                    for fac in types((f,g)):
                        if (f,g) == (4,5) and c == 8 and k%5:
                            continue
                        if c == 5 and f == g == 5 and len(fac) == 2:
                            continue
                        for b,mu,W,t in tail_values(fac):
                            E = up(W*eps)
                            if any(a*r+sg*mu-E > L*up(Q(2,c))+2*a*w+2*up(W*w)
                                   for a,sg,L in modes(c)):
                                continue
                            ns = c == 5 and k%2 == 0 and m%3
                            if ns and abs(mu-r-eps) > E+eps:
                                continue
                            for A,d,wh,L in auxiliary(F,m,k):
                                qh = Q(A,k)
                                x = mu-qh
                                if wh > W or t+qh**2+max(0,abs(x)-E)**2 > 1:
                                    continue
                                if val(k*k*B) == val(c) and qh != z:
                                    continue
                                if max(0,abs(x)-E)**2 > (W-wh)*(s+eps):
                                    continue
                                if ns:
                                    offset = abs(s+(z-qh)/2)
                                    angle = abs(Q(L-d,2*k*B))
                                    if abs(offset-up(Q(5))*angle) > (
                                        p+up(W*p)+eps+angle/SCALE):
                                        continue
                                # D direction centered at -(a*s+sg*x).
                                radius = E+2*up((W-wh)*p)
                                width = eps+2*p
                                if anti(F,s,None,m,k,x,None,d,L,width,radius):
                                    yield F,(f,g),fac,b,m,k,A,d


def finite():
    counts = Counter()
    for F in conductors():
        c = F.c
        for zs,fac,b in statics(F):
            if c == 8 and zs in ((4,8,8),(5,5,10)):
                continue
            if not static_options(c,zs,fac):
                continue
            for m,k,e,M,s in coarse(F,zs,fac,b):
                counts['coarse'] += 1
                j = height(F,zs,m,k,e,M,s)
                if j is None:
                    continue
                counts['profiles'] += 1
                assert all(t < 3 for t,d,f in fac)
                for B,A,d,qd,v in last(F,zs,fac,m,k,e,s,j):
                    if zs[1] == 4:
                        h = zs[2]
                        if h == 4:
                            assert qd == (Q(1,3) if k == 12 else Q(1,4))
                        if h == 5:
                            assert qd <= Q(3,10)
                        if h == 16 and qd > Q(7,24):
                            assert (m,k,B[-1]) == (1,3,4)
                    counts['final'] += 1
                    yield (c,zs,m,k),s,j,B,A,d
    assert counts == {'coarse': 76214, 'profiles': 2148, 'final': 49}
    print("Finite counts",dict(counts))


def verify():
    small = [(n,k,t) for F in conductors() for n,k,t,_ in small_H(F)]
    print("Small H",small)
    assert small == [(2,30,(5,10,10)),(2,50,(5,5,25)),(4,30,(5,30,30))]
    upper = {(c,t,b) for c,t,fac,b in large_H()}
    print("Large H",sorted(upper))
    assert upper == {(5,(4,5,20),(2,1,8)),
                     (8,(4,6,12),(2,0,6)),(8,(4,6,12),(2,2,2)),
                     (8,(4,6,12),(2,2,4))}
    assert Q(19,10) > 3*up(Q(2,5))+Q(16,10**7)+2*up(Q(14,10**7))
    tail = set()
    for F,(f,g),fac,b,m,k,A,d in tail_candidates():
        assert f == 4 and len(fac) == 2
        if (g,m,k) == (5,3,8):
            assert (b,A,d) == ((2,1),4,0)
        if g%4 == 0:
            assert b == (2,g//2-2)
        tail.add((F.c,g,b,m,k,A,d))
    print("Large h",len(tail),"records",sorted({(c,g,m,k) for c,g,b,m,k,A,d in tail}))
    assert len(tail) == 20
    assert {(c,g,m,k) for c,g,b,m,k,A,d in tail} == (
        {(5,g,1,3) for g in (5,6,7,8,9,10,12,14,16,18,20)}
        | {(5,5,3,k) for k in (6,7,8)}
        | {(5,6,3,k) for k in (6,7)} | {(8,6,1,6)})
    records = Counter()
    for key,s,j,b,A,d in finite():
        c,zs,m,k = key
        records[key] += 1
        if c == 5 and zs == (4,5,20):
            assert (b,A,d) == ((2,1,6),3,1)
        if c == 5 and zs == (4,5,5):
            assert (A,d) in {(2,6),(4,-8),(4,0),(8,-4),(10,-14),(10,-10)}
        if c == 5 and zs == (4,4,16):
            assert j >= 15
        if c == 5 and zs == (4,4,5):
            assert j >= (6 if k == 8 else 12)
    print("Final records")
    for key in sorted(records):
        print(*key,records[key])
    assert records == {
        (5,(4,4,5),3,8):6, (5,(4,4,5),3,16):2,
        (5,(4,4,16),1,3):6, (5,(4,4,16),3,6):1,
        (5,(4,5,5),3,16):6, (5,(4,5,20),2,15):1,
        (5,(4,8,8),3,8):5, (5,(4,20,80),1,3):2,
        (8,(4,4,4),1,12):1, (8,(4,4,4),1,16):1,
        (8,(4,4,8),1,8):18
    }


if __name__ == "__main__":
    verify()

