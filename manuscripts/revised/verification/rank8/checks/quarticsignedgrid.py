"""Signed complement with rational lengths or evaluations. Scaled integer intervals."""
from fractions import Fraction as F
from math import isqrt, gcd
from functools import lru_cache

S = 10**22


def up(x, y):
    return -((-x)//y)


class I:
    """Outward integer bounds l/S and h/S."""
    def __init__(self, x, y=None):
        if y is None:
            self.l, self.h = S*x.numerator//x.denominator, up(S*x.numerator, x.denominator)
        else:
            self.l, self.h = x, y
            assert x <= y

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, b):
        if not isinstance(b, I):
            b = I(b)
        return I(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, int):
            return I(self.l*b, self.h*b) if b >= 0 else I(self.h*b, self.l*b)
        if not isinstance(b, I):
            b = I(b)
        p = (self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h)
        return I(min(p)//S, up(max(p), S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        assert isinstance(b, int) and b > 0
        return I(self.l//b, up(self.h, b))

    def root(self):
        return I(isqrt(self.l*S), isqrt(self.h*S)+1)

    def integer(self):
        return up(self.l, S) <= self.h//S


def square(x):
    return x >= 0 and isqrt(x)**2 == x


@lru_cache(maxsize=None)
def sf(n):
    assert n > 0
    p = 2
    while p*p <= n:
        while n % (p*p) == 0:
            n //= p*p
        p += 1
    return n


def two(A, B, C, D, y, z):
    # At least two roots below y/z.
    terms = (1, A*z-4*y, 6*y*y-3*A*y*z+B*z*z,
             -4*y**3+3*A*y*y*z-2*B*y*z*z+C*z**3,
             y**4-A*y**3*z+B*y*y*z*z-C*y*z**3+D*z**4)
    signs = [v > 0 for v in terms if v]
    return sum(i != j for i, j in zip(signs, signs[1:])) >= 2


def polynomials():
    # D is the constant coefficient, u a rational resolvent root.
    for A in range(5, 72):
        for D in range(1, 1+min(261, (A**4-1)//256)):
            if A**4 % D:
                continue
            for u in range(isqrt(4*D-1)+1, (3*A*A-1)//8):
                if u*u % D:
                    continue
                W = u*u-4*D
                if W and square(W):
                    continue
                # V*W is a square. Each nonzero term is nonsquare.
                if W:
                    d = sf(W)
                    options = (d*k*k for k in range(1+isqrt((A*A-1)//d)))
                else:
                    options = (v for v in range(A*A) if not square(v))
                for V in options:
                    if (A*A-V) % 4:
                        continue
                    B = u+(A*A-V)//4
                    if 8*B >= 3*A*A or A*A <= 2*(B+u) or B*B % D:
                        continue
                    for w in sorted({isqrt(V*W), -isqrt(V*W)}):
                        if (A*u-w) % 2:
                            continue
                        C = (A*u-w)//2
                        if C <= 0 or C**4 % (D**3) or 16*C >= A**3:
                            continue
                        if not two(A, B, C, D, 500-7*A, 354):
                            continue
                        R = (B-u)**2-4*(A*C-4*D-u*(B-u))
                        if R <= 0:
                            continue
                        if square(R):
                            b = (B-u-isqrt(R))//2
                            if u >= b:
                                continue
                            roots = [u, b, B-u-b]
                            if any(square(A*A-4*(B-x)) and square(x*x-4*D) for x in roots):
                                continue
                        else:
                            if not square(R*(V or W)):
                                continue
                            roots = [u]
                        yield A, B, C, D, roots


def klein(A, B, C, D, roots, N):
    # Pair 0 with the three other positions in decreasing order of alpha.
    V = [A*A-4*(B-u) for u in roots]
    assert min(V) > 0
    signs = [1 if A**3-4*A*B+8*C > 0 else -1, -1, -1]
    G = [I(v).root()*sg for v, sg in zip(V, signs)]
    d = list(map(sf, V))
    alpha = [(A+sum(G))/4] + [(A+2*x-sum(G))/4 for x in G]
    for i in range(N+1):
        if (2*i-N)**2*d[0] > V[0]:
            continue
        for j in range(N+1-i):
            w = [2*i-N, 2*j-N, N-2*(i+j)]
            if w[1]**2*d[1] > V[1] or w[2]**2*d[2] > V[2]:
                continue
            Q = [g*h/v for g, h, v in zip(G, w, V)]
            if any((sum(Q)-x).l > 0 for x in Q):
                continue
            yield alpha, [sum(Q)/4] + [(2*x-sum(Q))/4 for x in Q]


def cyclic(A, B, C, D, roots, N):
    # j=n_2 and k=n_1-n_3. Choose alpha_3>alpha_1.
    u = roots[0]
    V, W = A*A-4*(B-u), u*u-4*D
    H = A*A-2*(B+u)
    d = sf(V or W)
    for sign in (1, -1) if V else (0,):
        G = I(V).root()*sign
        L = G*(A*u-2*C)/V if V else -I(W).root()
        a = ((A+G)*(A+G)/4-2*(u+L)).root()
        b = ((A-G)*(A-G)/4-2*(u-L)).root()
        if (G-a+b).l > 0:
            continue
        alpha = [(A+G-2*a)/4, (A-G-2*b)/4, (A+G+2*a)/4, (A-G+2*b)/4]
        for j in range(N+1):
            if (2*j-N)**2*d > V:
                continue
            if V:
                choices = [G*(2*j-N)/V]
            else:
                bound = isqrt(4*W//d)
                choices = [-L*m/(2*W) for m in range(-bound, bound+1)]
            for k in range((N-j) % 2, N-j+1, 2):
                if 4*(j*j+k*k) > H:
                    break
                x = (a*j-b*k)/H
                if x.l > 0:
                    continue
                y = (b*j+a*k)/H
                for Q in choices:
                    if (Q+x+y).l > 0:
                        continue
                    yield alpha, [(Q+2*x)/4, (-Q+2*y)/4, (Q-2*x)/4, (-Q-2*y)/4]


def test_products(alpha, offset, add):
    # Differences of unit coefficients for X_i X_(i+j).
    for j in range(4):
        vals = [alpha[i]*alpha[add(i, j)] for i in range(4)]
        for k in (1, 2, 3):
            v = sum((vals[i]-vals[add(i, k)])*offset[i] for i in range(4))
            if not v.integer():
                return False
    return True


def evaluations(alpha, offset, add, T):
    # Rational supplementary evaluations give integral traces of X_0 (X_0 - X_j).
    tests = []
    for j in (1, 2, 3):
        w = [alpha[i]*(alpha[i]-alpha[add(i,j)]) for i in range(4)]
        tests.append((sum(w), 4*sum(x*y for x,y in zip(w,offset))))
    m, u = tests[0]
    assert up(m.l,S) == m.h//S > 0
    M = m.h//S
    lo = max(F(1,4), F(-4*offset[0].h,S),
             max(F(-500*x.h,118*S) for x in offset[1:]))
    for k in range(up((m*lo+u).l,4*S), (m*T+u).h//(4*S)+1):
        t = (4*k-u)/M
        if t.h <= -4*offset[0].h or t.h < lo*S or t.l > T*S:
            continue
        if any(not ((a*t+b)/4).integer() for a,b in tests):
            continue
        yield [x+t/4 for x in offset]


def lower_square(x):
    """Lower bound on x**2 multiplied by S."""
    z = max(x.l, -x.h, 0)
    return z*z//S


def projected(alpha, w, A, B, D, roots, lo, hi):
    """On one closed interval, use the affine coefficients of p at both ends."""
    p0, p1 = [[a*(x+t/4) for x,a in zip(w,alpha)] for t in [lo,hi]]
    def dot(row, c):
        return sum(x*t for x,t in zip(row,c))
    def keep(f, *parts):
        q = p = 0
        for c in parts:
            q += lower_square(dot(w,c))
            a, b = dot(p0,c), dot(p1,c)
            p += lower_square(I(min(a.l,b.l),max(a.h,b.h)))
        return (f*q <= gcd(f,4)*S and f*p <= gcd(f,2)*S and
                f*p + isqrt(f*q*S) <= 2*S)
    for i,u in enumerate(roots):
        d = sf(A*A-4*(B-u) or u*u-4*D)
        f = d if d%4 == 1 else 4*d
        if len(roots) == 1:
            re, im = (1,0,-1,0), (0,1,0,-1)
            return (keep(f,(1,-1,1,-1)) and
                    ((f%2 and keep(15,re,im)) or keep(max(16,4*d),re,im)))
        if not keep(f,[1]+[1 if j==i else -1 for j in range(3)]):
            return False
    return True


def check():
    counts = [0]*6
    last = []
    for A, B, C, D, roots in polynomials():
        counts[0] += 1
        cyc = len(roots) == 1
        add = (lambda i,j: (i+j) % 4) if cyc else (lambda i,j: i^j)
        for N in range((A-4+3)//4, A):
            if N > A-4 and (118*A <= 125*N or not two(A,B,C,D,118*A-125*N,354)):
                continue
            counts[1] += 1
            T = min(F(1), F(N, A-4))
            for alpha, offset in (cyclic if cyc else klein)(A,B,C,D,roots,N):
                if (offset[0]+T/4).h <= 0 or any((x+T*F(118,500)).h<0 for x in offset[1:]):
                    continue
                counts[2] += 1
                if not test_products(alpha, offset, add):
                    continue
                counts[3] += 1
                assert T <= F(2, 3)
                lo = max(F(1,4), F(-4*offset[0].h,S),
                         max(F(-500*x.h,118*S) for x in offset[1:]))
                mid = (lo+T)/2
                if not any(projected(alpha,offset,A,B,D,roots,x,y)
                           for x,y in [(lo,mid),(mid,T)]):
                    continue
                counts[4] += 1
                last.append((A,N))
                if A == 12:
                    # H |qhat|^2 = j^2 + k^2 is integral on the faithful mode.
                    assert cyc and N == 4 and T == F(1,2)
                    u = roots[0]
                    H = A*A-2*(B+u)
                    x, y = offset[0]-offset[2], offset[1]-offset[3]
                    assert H*(x*x+y*y).h < S and A*A-4*(B-u) == 80
                else:
                    assert A > 6 and (A-6)*lo > N-1
                for q in evaluations(alpha,offset,add,T):
                    counts[5] += 1
    assert last == [(12,4),(16,4),(20,4),(28,7),(29,8)], last
    assert counts == [345,8517,166,14,5,0], counts
    return counts


def run():
    print('Quartic signed reciprocals',check())


if __name__ == '__main__':
    run()
