"""Common integer certificate for both cubic spectra. Run with Python 3.9+."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, lcm

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

ONE, R = (1, 0, 0), (0, 1, 0)


def add(x, y):
    return tuple(a+b for a,b in zip(x,y))


def sub(x, y):
    return tuple(a-b for a,b in zip(x,y))


def scale(x, a):
    return tuple(a*i for i in x)


@lru_cache(None)
def factors(n):
    assert n > 0
    out = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = 1
    return out


def divisors(n):
    ds = [1]
    for p,e in factors(n).items():
        ds = [m*p**i for m in ds for i in range(e+1)]
    return ds


class Field:
    """Integral coordinates on 1, r, r^2 in a simplest cubic field."""
    def __init__(self, c):
        self.c = c
        self.p = c if c != 9 else 3
        self.m = m = {7:-1, 9:0, 13:1, 19:2}[c]
        self.S = (m+2, m, -1)      # sigma r = -(r+1)/r
        self.U = (0, 0, 1)
        self.V = self.mul(self.S, self.S)
        self.tr2 = m*m + 2*m + 6
        assert self.norm(R) == self.norm(self.S) == 1
        self.bases()
        self.logarithms()

    def mul(self, x, y):
        a,b,d = x
        e,f,g = y
        m = self.m
        h = d*g
        k = b*g + d*f + m*h
        return a*e+k, a*f+b*e+h+(m+3)*k, a*g+b*f+d*e+(m+3)*h+m*k

    def power(self, x, r, n=None):
        if r < 0:
            assert self.norm(x) == 1
            return self.power(self.adj(x), -r, n)

        def mul(x, y):
            z = self.mul(x, y)
            return z if n is None else tuple(t % n for t in z)

        out = ONE
        while r:
            if r % 2:
                out = mul(x, out)
            x = mul(x, x)
            r //= 2
        return out

    def sig(self, x):
        a,b,d = x
        s,t,u = self.S
        v,w,z = self.V
        return a+b*s+d*v, b*t+d*w, b*u+d*z

    def adj(self, x):
        y = self.sig(x)
        return self.mul(y, self.sig(y))

    def norm(self, x):
        t = self.mul(x, self.adj(x))
        assert t[1:] == (0,0)
        return t[0]

    def tr(self, x):
        a,b,d = x
        return 3*a + self.m*b + self.tr2*d

    def variance(self, x):
        return (3*self.tr(self.mul(x,x))-self.tr(x)**2)//2

    def bases(self):
        units = {scale(self.mul(self.power(R,i), self.power(self.S,j)),sign)
                 for i,j,sign in product(range(-6,7),range(-6,7),(-1,1))}
        for i,j,k in product(range(-5,6),range(-2,3),range(-2,3)):
            z = add((i,j,0), scale(self.S,k))
            if abs(self.norm(z)) == 1 and self.tr(self.mul(z,z)) <= 31:
                assert z in units
        if self.c == 9:
            pi = (2,1,0)
            pi2 = self.mul(self.mul(pi,pi),self.adj(self.V))
            pairs = [(0,0),(1,2),(2,1)]
        else:
            pi = (1,1,1)
            pi2 = self.mul(self.mul(pi,pi),self.adj(self.U))
            pairs = [(0,0),(2,1),(1,2)]
        self.rays = []
        for j,((x,y),z) in enumerate(zip(pairs,(ONE,pi,pi2))):
            C = self.p**j
            assert self.norm(z) == C
            unit = self.mul(self.power(self.U,x), self.power(self.V,y))
            assert self.power(z,3) == scale(unit,C)
            self.rays.append((z,x,y,C,self.p if j else 1))

    def logarithms(self):
        for p in {7:(61,13), 9:(7,), 13:(), 19:(67,)}[self.c]:
            x = self.power(self.U,p**3-1,p**3)
            assert x[0]%p == 1 and x[1]%p == x[2]%p == 0
            z = tuple((a-b)//p for a,b in zip(x,ONE))
            t = sub(z,scale(self.mul(z,z),p*pow(2,-1,p**2)))
            u = self.sig(t)
            minors = [t[i]*u[j]-t[j]*u[i] for i,j in ((0,1),(0,2),(1,2))]
            assert gcd(p*p,*minors) == (1 if p == 13 else p)


def shapes(f, bits, max_scale):
    """Return Z, A, B, C, delta and the three trace numerators."""
    b,u,v = {7:(124,2,6),9:(187,7,4),13:(265,11,3),19:(350,14,2)}[f.c]

    def polynomial(x):
        return x**3-100*f.m*x*x-10000*(f.m+3)*x-10**6

    assert polynomial(b) < 0 < polynomial(b+1)
    assert b**8 > 2**u*100**8 and (b+101)**8 > 2**v*(b+1)**8
    x = ONE
    for i in range(4*bits//u+1):
        y = x
        for k in range((4*bits-1-u*i)//v+1):
            for pi,a,_,C,d in f.rays:
                if i == a == 0:
                    continue
                z = f.mul(y,pi)
                A = f.tr(z)
                if A >= 2**bits:
                    continue
                t = f.sig(z)
                w = f.mul(t,f.sig(t))
                B = f.tr(w)
                G = (B*B-3*A*C, A*A*B-9*A*C, f.tr(f.mul(w,f.mul(t,t)))-A*C)
                assert all(h%C == 0 for h in G)
                if max_scale is None or gcd(*G)*max_scale > A*C:
                    yield z,A,B,C,d,tuple(h//C for h in G)
            y = f.mul(y,f.V)
        x = f.mul(x,f.U)


def companions(f):
    """Enumerate H=M/W with all three conjugates below K."""
    K = 10100
    out = []
    extra = set()
    for W,A,B,C,d,G in shapes(f,16,None):
        for M in range((A//d+1)*d,min(2**16,3*K*C//B+1),d):
            if M**3 >= K**3*C:
                break
            N = M**3//C
            if N%(f.c**2) or N < 4*f.c**2 or f.c*(A*A-3*B) > M*M:
                continue
            # Three elementary symmetric functions of the positive K-H_i.
            a,b = M*B//C, M*M*A//C
            if 3*K <= a or 3*K*K-2*a*K+b <= 0 or K**3-a*K*K+b*K-N <= 0:
                continue
            out.append((W,A,B,C,M,G))
            extra.update(p for p in factors(gcd(M,A,B)) if p%3 == 1 and p != f.p)
    cap = max(x[4] for x in out)
    print('Companions, maximal M, additional primes',f.c,len(out),cap,sorted(extra))
    assert (len(out),cap,sorted(extra)) == {
        7:(5282,18571,[13]), 9:(3237,7803,[7]), 13:(1147,12168,[])
    }[f.c]
    return out,cap


def partitions(n, m, count=4):
    """Return nondecreasing f_i >= 3 with sum(n/f_i)=m and f_i dividing n."""
    ds = sorted(d for d in divisors(n) if 3*d <= n)

    def gen(j,u,r,seq):
        if r == 1:
            if ds[0] <= u <= ds[j] and n%u == 0:
                yield seq + (n//u,)
            return
        for k in range(j,-1,-1):
            d = ds[k]
            if r*d < u:
                break
            if d+(r-1)*ds[0] <= u:
                yield from gen(k,u-d,r-1,seq+(n//d,))

    if ds:
        yield from gen(len(ds)-1,m,count,())


def rational(c, zs):
    triples = scales = 0
    out = []
    for z,A,B,C,d,G in zs:
        if gcd(*G) <= A:
            continue
        triples += 1
        for L in divisors(gcd(*G)):
            if L <= A or L%d or (L-A)%d:
                continue
            N = L**3//C
            if N < 5*c*c or N%(c*c) or 20*A < 3*L or c*(A*A-3*B) > L*L:
                continue
            scales += 1
            for fs in partitions(L//d,(L-A)//d):
                if fs[0] == 3 and not any((3*A-L)*g == 3*L and g%3 == 0 for g in fs[1:]):
                    continue
                out.append((z,L,fs))
    print('Rational shapes, scales, spectra',c,triples,scales,len(out))
    assert (triples,scales,len(out)) == {
        7:(33,35,13), 9:(20,14,14), 13:(17,7,3), 19:(14,5,0)
    }[c]
    for z,L,fs in out:
        print('  Z, L, f_i',z,L,fs)
    return out


def double(c, zs, hs):
    out = []
    count = 0
    for z,A,B,C,d,G in zs:
        for b in divisors(gcd(*G)):
            for W,R,S,T,M,J in hs:
                L = M*b
                n = b*(M-R)-A
                if n <= 0 or L%n or n%d:
                    continue
                F = L//n
                if F < 4:
                    continue
                N,O = L**3//C,M**3//T
                if N < 5*c*c or N%O or N%(c*c):
                    continue
                if isqrt(N*O*F)**2 != N*O*F:
                    continue
                if c*(A*A-3*B + b*b*(R*R-3*S)) > L*L:
                    continue
                count += 1
                if any((x+b*y)%L for x,y in zip(G,J)):
                    continue
                out.append((z,L,W,M,F))
    print('Double shapes, preliminary, final',c,len(zs),count,len(out))
    assert (len(zs),count,len(out)) == {
        7:(377,24,4), 9:(220,2,0), 13:(157,0,0)
    }[c]
    for t in out:
        print('  Z, L, W, M, F',*t)
    return out


def indicators(f, z, L, fs):
    """Unramified disk at two. Y=Z*e, not the dimension e, is bounded."""
    wanted = defaultdict(list)

    def choices(g):
        if g % 2:
            return (1,)
        step = 2 if fs.count(g) == 1 else 1
        b = isqrt(7*g)//step*step
        return range(-b, b+1, step)

    def positive(a, q, h, r):
        # Apply the two inequalities after clearing L squared.
        gamma_L = L+q+h*f.tr(z)
        cost = 3*sum(((x+h)*(L//g))**2 for x, g in zip(a, fs))
        return cost <= gamma_L*(r*L-gamma_L)

    traces = defaultdict(set)
    for a in product(*(choices(g) for g in fs)):
        if any(fs[i]==fs[i+1] and a[i]>a[i+1] for i in range(3)):
            continue
        q = L-sum(x*(L//g) for x, g in zip(a, fs))
        if abs(q) > L or q % 2:
            continue
        if not (positive(a, q, 2, 4) and positive(a, q, -2, 3)):
            continue
        for k in (5, 7):
            n = k*L-sum(x*x*(L//g) for x, g in zip(a, fs))
            if n >= 0 and n % 4 == 0:
                wanted[q, n].append((k, a))
                traces[q % 6].add(q)

    c = f.c
    frob = f.sig if f.m % 2 == 0 else lambda x: f.sig(f.sig(x))
    assert all(t % 2 == 0 for t in sub(frob(R), f.U))
    bound = isqrt(L*L//(3*c*c))
    C, Zadj = f.norm(z), f.adj(z)
    for j, l in product(range(-bound, bound+1), repeat=2):
        if 4*c*c*(j*j-j*l+l*l) > L*L:
            continue
        y = add(scale(R, 2*j), scale(f.S, 2*l))
        # The unknown integer term drops out of the variance.
        u = frob(y)
        A = c*f.variance(add(scale(z, 2), u))
        B = 4*c*f.variance(sub(z, u))
        d = 9*L*L-A-B
        if d < 0 or d*d < 4*A*B:
            continue
        for q in traces[f.tr(y) % 6]:
            Y = add(y, scale(ONE, (q-f.tr(y))//3))
            eC = f.mul(Y, Zadj)
            if any(x % (2*C) for x in eC):
                continue
            e = tuple(x//C for x in eC)
            for k, a in wanted[q, f.tr(f.mul(e, Y))]:
                yield k, a, e


def conductors():
    """Bound on c, unramified inert two and split two."""
    def v(n):
        return (n & -n).bit_length()-1
    count = 0
    for c in range(31,178):
        primes = factors(c//9 if c%9 == 0 else c)
        if not all(p%3 == e == 1 for p,e in primes.items()):
            continue
        count += 1
        if c in (31,37,43):
            assert (pow(2,(c-1)//3,c) == 1) == (c != 37)
            if c != 37:
                assert all(pow(p,(c-1)//3,c) != 1 for p in (5,7))
        if c not in (31,43):
            U = 6000 if c == 37 else 1200
            a = Q(570 if c == 37 else 444,1000)
            assert c*a*a >= 12 and Q(2,3)-a > Q(9,U)
            assert (Q(2,3)-a-Q(9,U))**2*U > 54
            assert 20*U*U < 910**3
            for h in range(4,910):
                n = lcm(c*c, h**3)
                if n >= 20*U*U:
                    continue
                ds = sorted(d for d in divisors(h) if d >= 4)
                for fs in combinations_with_replacement(ds,4):
                    if lcm(*fs) != h:
                        continue
                    if h%2 == 0 and sum(v(d)==v(h) for d in fs)%2 == 0:
                        continue
                    A = h-sum(h//d for d in fs)
                    if 20*A < 3*h or c*A*A > 4*h*h or n*A >= 3*U*U*h:
                        continue
                    # A=h*s and B=h^2(3L-1)
                    B = 3*A*A+9*sum((h//d)**2 for d in fs)-h*h
                    if h%2 and 2*A*h < B:
                        continue
                    D0 = max(isqrt(n*A//(3*h)), n*(c*A*A-h*h)//(9*c*h*h))
                    r = Q(B+A*h,h*h)-a-Q(9,D0)
                    assert r>0 and r*r*D0>54
        if c == 37:
            continue
        rad = c//3 if c%9 == 0 else c
        out = set()
        for triple in combinations_with_replacement(range(4,15),3):
            g = triple[-1]
            m = rad//gcd(rad, lcm(*triple))
            for j in range(5):
                z = m*2**j
                F = z*(1+2*((g+z-1)//(2*z)))
                assert F >= g and F-2*z < g
                vals = tuple(map(v,triple))+(j,)
                if max(vals) and vals.count(max(vals))%2 == 0:
                    continue
                s = 1-sum(Q(1,y) for y in triple)-Q(1,F)
                if c*s*s <= 4:
                    out.add(triple)
                    if triple == (4,5,6):
                        assert j == 0
                    if triple == (4,4,6):
                        assert j >= 2
        expected = {(4,4,4)} if c in (31,43,61,63,67) else set()
        if c == 31:
            expected.update((4,4,g) for g in range(5,9))
            expected.update([(4,5,5),(4,5,6)])
        if c == 43:
            expected.add((4,4,5))
        if c == 63:
            expected.add((4,5,6))
        assert out == expected
    assert count == 20
    print('Cubic conductors at least 31 tested',count)


def double_tests(f, records):
    """Check the exact field arithmetic in the four rows at conductor seven."""
    expected = [((0,0,1),14,(1,1,1),14,7),
                ((1,3,2),28,(0,1,3),28,7),
                ((-3,3,22),196,(1,3,2),28,7),
                ((-9,63,187),2366,(1,1,1),14,7)]
    assert sorted(records)==sorted(expected)
    def divide(x,z):
        n=f.norm(z)
        a=f.mul(x,f.adj(z))
        assert all(t%n==0 for t in a)
        return tuple(t//n for t in a)
    for j,(Z,L,W,M,F) in enumerate(expected,1):
        D=divide(scale(ONE,L),Z)
        H=divide(scale(ONE,M),W)
        if j==3:
            assert (f.tr(D),f.tr(H))==(8820,476)
            assert all((8820+k*k*476+7*(4-3*k)**2)%49 for k in (0,1))
            continue
        rho=f.mul(f.sig(Z),f.adj(Z))
        assert f.norm(Z)%2 and tuple(t%2 for t in rho)=={
            1:(0,1,1),2:(0,1,0),4:(1,1,0)}[j]
        if j==4:
            assert (f.tr(D),f.tr(H))==(413202972,28)
        if j==2:
            W,=(w for w in (W,f.sig(W),f.sig(f.sig(W))) if all(x%4==0 for x in add(Z,w)))
            u=divide(W,Z)
            assert W==(7,-3,-2) and u==(127,-32,-56)
            B=[(1,3,1),(2,5,2),(2,6,3)]
            assert all(f.tr(f.mul(u,f.mul(v,w)))==7*(v==w) for v,w in product(B,repeat=2))
            assert f.norm(u)==7  # det Tr(uab)/7 on the power basis is 49*7/7**3
            powers=[]
            for signs in product((1,-1),repeat=3):
                h=scale(ONE,3)
                for v,s in zip(B,signs):
                    h=add(h,scale(v,s))
                powers.append(f.variance(f.mul(h,W)))
            assert sorted(powers)==[252,336,448,532,532,588,756,868]
    x,y,z=(0,2,1),(0,1,1),(2,2,0)
    assert f.mul(y,y)==add(ONE,add(x,y))
    assert f.mul(x,y)==add(x,add(y,z))
    assert f.mul(y,z)==add(scale(x,2),z)
    print("Four double spectra: trace, residue, lattice and product tests passed.")


def main():
    conductors()
    out = []
    for c in (7, 9, 13, 19):
        f = Field(c)
        hs, cap = companions(f) if c != 19 else ([], 1)
        zs = list(shapes(f, 360, cap))
        if hs:
            records = double(c, zs, hs)
            if c==7:
                double_tests(f,records)
        spectra = rational(c, zs)
        count = 0
        for z, L, fs in spectra:
            if fs.count(4)>=3:
                continue
            if c==7:
                if L==364:
                    assert 364%13==0 and all(g%13 for g in fs)
                    continue
                if L==567:
                    assert z==(16,72,81)
                    diff=[sub(f.sig(z),z),sub(f.sig(f.sig(z)),z)]
                    assert {Q(f.tr(f.mul(f.mul(x,x),f.adj(z))),L*f.norm(z))
                            for x in diff}=={3276026,1359215}
                    continue
                if fs==(4,4,7,56):
                    assert L==56 and f.norm(z)==1
                    continue
            count += 1
            assert L%2==0
            assert all(fs.count(g)<3 or (g in (5,6,8) and g**3%(c*c)) for g in fs)
            for k, a, e in indicators(f, z, L, fs):
                def moment(j):
                    return (Q(f.tr(f.mul(f.power(e,j),z)),L)
                            +sum(Q(x**j,g) for x,g in zip(a,fs)))
                out.append((c,fs,k,moment(3),moment(4)))
                assert moment(3)%2==1 and moment(4)%2==0
        assert count=={7:6,9:12,13:3,19:0}[c]
    print("Cubic indicators on 21 spectra before parity",len(out))
    assert sorted(out)==[
        (7,(4,4,8,28),5,217,20252),
        (7,(4,4,8,28),5,345,39828),
        (7,(4,7,7,8),5,269,27746)]
    for record in sorted(out):
        print('  c, f_i, k, moments 3 and 4',*record)


if __name__ == '__main__':
    main()
