"""Exact three-pair certificate, conductor five. Run with Python 3.9+."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache, lru_cache
from math import isqrt, lcm

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

# Entries of Q(sqrt(5)) are a+b*phi.
def mul(x, y):
    a, b = x
    c, d = y
    return a*c+b*d, a*d+b*c+b*d

def scale(x, r):
    return x[0]*r, x[1]*r

def conj(x):
    return x[0]+x[1], -x[1]

def trace(x):
    return 2*x[0]+x[1]

def smaller(x, y):
    a, b = y[0]-x[0], y[1]-x[1]
    t = 2*a+b
    return (t >= 0 or 5*b*b > t*t) if b > 0 else (t > 0 and t*t > 5*b*b)

@cache
def phi(j):
    if j < 0:
        return scale(conj(phi(-j)), -1 if j % 2 else 1)
    a, b = 1, 0
    for _ in range(j):
        a, b = b, a+b
    return a, b

def num(j):
    return phi(j)[1] if j % 2 else trace(phi(j))

def G(j, k=1):
    return mul(phi(j), (-k, 2*k) if j % 2 else (k, 0))

def inv(j):
    return scale(conj(G(j)), 1 if j % 2 else 5)   # 5*k/G_j(k)

def divides(n, d, j, k):
    return d % (5*k if n % 2 == 0 and j % 2 else k) == 0

def det_ok(f, n, j, i):
    return (isqrt(f)**2 != f) == bool((1+n+j+i) % 2)

@cache
def pairs(bound):
    out = []
    j = 1
    while smaller(phi(2*j), (bound-1, 0)):
        c = inv(j)[1]
        for k in range(num(j)+1, 2*bound//trace(G(j))+1):
            if j % 2 == 0 and k % 5:
                continue
            if (j, k) == (1, 2) or abs(c) >= k:
                continue
            if smaller(G(j, k), (bound, 0)):
                out.append((j, k, G(j, k), num(j), c))
        j += 1
    return out

FS = sorted({d*b*b for b in range(1, 23) for d in (1, 5) if 4 <= d*b*b < 512})

def involution():
    for n in (1, 2, 4, 5):
        for d in range(2, 150, 4):
            if not smaller(G(n, d), (54 if n % 3 == 1 else 370, 0)):
                continue
            if not divides(n, d, 1, 2):
                continue
            for f in FS:
                if d % f:
                    continue
                r = Q(1, 2)-Q(1, f)-Q(num(n), d)
                if r <= 0:
                    continue
                for i in range(1, 11):
                    h = num(i)/r
                    if h.denominator != 1 or i % 2 == 0 and h % 5:
                        continue
                    assert not (divides(n, d, i, int(h)) and det_ok(f, n, 1, i))


def gram(j, k):
    p, q = phi(-(j//2))
    if j % 2:
        return k, k, 0, p, q
    return 3*k//5, 2*k//5, -k//5, p, q

def rational_values(f):
    if f % 2:
        return [1]
    r = isqrt(min(7*f, f*f//2))
    return range(max(2-f, -2*(r//2)), r+1, 2)

def mode(j, x):
    # Denominator 5*k. Store trace of y, trace of x*y, phi coefficients
    # of y and 1/F, and trace of 1/F.
    y = mul(x, inv(j))
    return trace(y), trace(mul(x, y)), y[1], inv(j)[1], 5*num(j)

@lru_cache(maxsize=12)
def modes(j, k):
    p2, q2, _, p, q = gram(j, k)
    a, b = isqrt(6*(p2-p*p)), isqrt(6*(q2-q*q))
    out = []
    for u in range(p-a, p+a+1):
        for v in range(q-b, q+b+1):
            if (p2-u) % 2 or (q2-v) % 2:
                continue
            x = mul(phi(j//2), (u, v))
            if k % 2 and x != phi(2*j):
                continue
            t = mode(j, x)
            if t[1] <= 35*k:
                out.append(t)
    return out


def roots(x, a, b):
    # Test x <= sqrt(a)+sqrt(b) with nonnegative radicands.
    return a >= 0 and b >= 0 and (x <= 0 or x*x <= a+b or (x*x-a-b)**2 <= 4*a*b)

def preliminary():
    involution()
    for j, k, _, m, b in pairs(512):
        for i, h, _, r, c in pairs(512):
            t = Q(1, 5)-Q(b*b, 5*k*k)-Q(c*c, 5*h*h)
            if max(0, 1-Q(3, 512)-Q(m, k)-Q(r, h))**2 <= t:
                assert (j, k, i, h) == (1, 3, 1, 3)
    B = 22500
    for f in (4, 5, 9):
        for j, k, _, m, b in pairs(144):
            s = 1-Q(1, f)-Q(m, k)
            if max(0, s-Q(4, B))**2 > 2*(Q(1, 5)-Q(b*b, 5*k*k)):
                continue
            for x, t, e, _, _ in modes(j, k):
                for z in rational_values(f):
                    q = 1-Q(z, f)-Q(x, 5*k)
                    R = 7-Q(z*z, f)-Q(t, 5*k)
                    if q*q > s*R or 2*Q(z*z, f*f)+Q(x, 5*k)**2+q*q/2 > 1:
                        continue
                    assert any(not roots(abs(a*s+q)-Q(4*a, B), 8*R/B,
                                         2*(Q(C*C, 5)-Q((a*b+e)**2, 5*k*k)))
                               for a, C in ((0, 1), (4, 3)))


def profiles():
    for f in FS:
        for j, k, g, m, b in pairs(144):
            for i, h, z, r, c in pairs(22500 if f < 16 else 512):
                if smaller(z, g):
                    continue
                L = lcm(f, k, h)
                M = L-L//f-m*(L//k)-r*(L//h)
                if M <= 0:
                    continue
                R = L*L-(b*(L//k))**2-(c*(L//h))**2
                if 5*max(0, trace(z)*M-4*L)**2 <= R*trace(z)**2:
                    yield f, j, k, i, h, L, M, R

def powers(j, k, i, h, L, M, T):
    weights = (num(j)*(L//k), num(i)*(L//h), M)
    vals = (trace(phi(2*j)), trace(phi(2*i)), T)
    x = y = [1]*3
    for _ in range(2, 7):
        x, y = y, [(c*b-a) % L for c, a, b in zip(vals, x, y)]
        if sum(w*(a-1) for w, a in zip(weights, y)) % L:
            return False
    return True

def finite(f, j, k, i, h, L, M, R):
    for n in range(1, 121):
        v = num(n)
        if v % M and M % v:
            continue
        d, rem = divmod(v*L, M)
        if rem or (n % 2 == 0 and d % 5) or not smaller(G(i, h), G(n, d)):
            continue
        if (j, k) != (i, h) and not det_ok(f, n, j, i):
            continue
        if (5 if n % 2 else 1)*v*v*(5*M*M-R) > 20*M*M:
            continue
        triples = ((n, d), (j, k), (i, h))
        if not powers(j, k, i, h, L, M, trace(phi(2*n))):
            continue
        for p, a in triples:
            if a % f == 0 and all(divides(p, a, q, b) for q, b in triples):
                yield n, d, p == n and a == d

def periodic(j, k, i, h, L, M, odd):
    B = lcm(L, 10*M)
    x, y = phi(3 if odd else 6)
    start = x % B, y % B
    while True:
        v = y if odd else 2*x+y
        if v % M == 0:
            d = v//M*L
            T = 2*x*x+2*x*y+3*y*y
            if (odd or d % 5 == 0) and d % 2 == 0 and divides(odd, d, j, k) \
                    and divides(odd, d, i, h) and powers(j, k, i, h, L, M, T):
                return True
        x, y = (5*x+8*y) % B, (8*x+13*y) % B
        if (x, y) == start:
            return False


def scaled(X, factor):
    return tuple(z*factor for z in X)

def block(X, j):
    # Twice y-1/F' on the member whose U-value reduces to phi^2.
    # Coordinates here are the trace and the coefficient of sqrt(5).
    return (X[0]-X[4], (1 if j % 3 == 1 else -1)*(X[2]+X[3])) if j % 3 else (0, 0)

def indicator_pairs(j, k, i, h, L, imaginary, include_D):
    if imaginary:
        assert (j,k)==(i,h) and smaller(G(j,k),(80,0))
        # Each conjugate is bounded in absolute value by sqrt(3G/2)<11.
        # The two coordinates are no larger than the maximum absolute value.
        for u in range(-10, 11):
            for v in range(-10, 11):
                x = (u, v)
                if k % 2 and x != phi(2*j):
                    continue
                X = scaled(mode(j, x), L//k)
                if include_D or block(X, j) == (0, 0):
                    yield X, X
        return
    right = defaultdict(list)
    for y in modes(i, h):
        Y = scaled(y, L//h)
        right[block(Y, i) if not include_D else (0, 0)].append(Y)
    for x in modes(j, k):
        X = scaled(x, L//k)
        b = block(X, j) if not include_D else (0, 0)
        for Y in right[-b[0], -b[1]]:
            yield X, Y

def perron_value(n, d, q, w, S):
    x, y = mul(phi(n), (w, 0) if n % 2 else (-w, 2*w))
    if (x+q) % S or y % S:
        return
    z = ((x+q)//S, y//S)
    if any((a-b) % 2 for a, b in zip(mul(z, z), G(n, d))):
        return
    if d % 2 and z != phi(2*n):
        return
    return mode(n, z)

def indicators(f, j, k, i, h, L, M, odd, n=None, d=None, imaginary=False):
    # All trace, cost and contrast coefficients in X,Y,q,S have denominator A.
    A, S, t = 5*L, 5*M, 5*L//f
    if n is None and not imaginary:
        def early(X, b):
            e = 9*A*A-25*(X[2]+4*X[3])**2
            cost = 7*A-b*b*t-X[1]
            return roots(5*abs(4*S+A-b*t-X[0]), 5*e, 25*cost*(A//h)*num(i))
        if not any(early(scaled(x, L//k), b) for x in modes(j, k) for b in rational_values(f)):
            return
    for X, Y in indicator_pairs(j, k, i, h, L, imaginary, n is not None and n % 3):
        e0 = 25*(X[2]**2+Y[2]**2)
        e4 = 25*((X[2]+4*X[3])**2+(Y[2]+4*Y[3])**2)
        if e0 > A*A or e4 > 9*A*A:
            continue
        for b in rational_values(f):
            q = A-b*t-X[0]-Y[0]
            if X[0]**2+Y[0]**2+q*q+2*(b*t)**2 > A*A:
                continue
            r = (3 if imaginary else 7)*A-b*b*t-X[1]-Y[1]
            W = S*r-q*q
            c = 1 if odd else 5
            if W < 0 or c*isqrt(W//c)**2 != W:
                continue
            if n is None:
                if e0+5*q*q <= A*A and e4+5*(4*S+q)**2 <= 9*A*A:
                    yield b,Q(X[0],A),Q(Y[0],A),Q(q,A)
                continue
            w = isqrt(W//c)
            for sign in (1, -1):
                Z = perron_value(n, d, q, w*sign, S)
                if Z is None:
                    continue
                if any((x+y)*5*d+z*A for x, y, z in
                       zip(block(X, j), block(Y, i), block(Z, n))):
                    continue
                if e0*d*d+(Z[2]*A)**2 > (A*d)**2:
                    continue
                if e4*d*d+((Z[2]+4*Z[3])*A)**2 > 9*(A*d)**2:
                    continue
                yield b,Q(X[0],A),Q(Y[0],A),Q(q,A)
    return


def invariant_tests(f,j,k,i,h,S,points):
    # S, QD are the trace and indicator trace on the positive orbit.
    T,U = Q(num(j),k),Q(num(i),h)
    for b,QG,QH,QD in points:
        z = 2*S+QD
        if z*z+(2*T+QG)**2+(2*U+QH)**2+2*Q(2+b,f)**2 > 3+2*z:
            continue
        if (j,k)!=(i,h) and k%2 and (QG-2*T)**2>Q(20,21)*(1+QD-2*S):
            continue
        if f&(f-1)==0 and k%2 and h%2 and b>2:
            continue
        yield b,QG,QH,QD

def spectra():
    counts = Counter()
    survivors = set()
    real = set()
    repeated = defaultdict(set)
    imaginary = set()
    for F in profiles():
        counts['profiles'] += 1
        f, j, k, i, h, L, M, R = F
        distinct = (j, k) != (i, h)
        tests = [(n, d, pu, n % 2) for n, d, pu in finite(*F)]
        if 5*M*M <= R:
            tests += [(None, None, True, odd) for odd in (0, 1)
                      if not distinct or det_ok(f, odd, j, i)]
        for n, d, pu, odd in tests:
            if n is not None:
                counts['finite', pu] += 1
            viable = set(indicators(f,j,k,i,h,L,M,odd,n,d)) if det_ok(f,odd,j,i) else set()
            if distinct and not viable:
                continue
            if n is None and not periodic(j, k, i, h, L, M, odd):
                continue
            assert pu
            if not distinct:
                assert n is None or n % 3 == 0
                assert not viable
                key = f, j, k, odd
                repeated[key].add(n)
                choices = indicators(f,j,k,i,h,L,M,odd,n,d,True)
                if any(invariant_tests(f,j,k,i,h,Q(M,L),choices)):
                    imaginary.add(key)
                continue
            for b,QG,QH,QD in invariant_tests(f,j,k,i,h,Q(M,L),viable):
                survivors.add((f,j,k,i,h,b,QG,QH,QD))
            counts['real', n is not None] += 1
            real.add((f, j, k, i, h, odd))
            if f == 5:
                assert (n, d) == (5, 30)
            elif k == 4:
                assert n is None or n % 3 == 0
            else:
                assert n is None or n >= (21 if h <= 10 else 27)

    assert set(repeated) == {(4, 1, 3, 1), (16, 1, 3, 1), (484, 1, 3, 1),
                             (4, 1, 6, 1), (4, 2, 10, 0), (5, 2, 10, 0),
                             (4, 3, 6, 1), (4, 3, 7, 1), (4, 3, 8, 1)}
    assert all(n is None or n >= 21 for F in repeated if F[0] >= 16 for n in repeated[F])
    assert imaginary == {(4, 1, 3, 1)}
    assert survivors == {(4,1,3,i,h,2,Q(1,3),Q(1,5),Q(-1,30)) for i,h in [(1,5),(3,10)]}
    print("Invariant tests on distinct profiles",sorted(survivors))
    assert real == {(4, 1, 3, 1, 5, 1), (4, 1, 3, 3, 10, 1),
                    (4, 1, 3, 3, 26, 1), (4, 1, 3, 3, 32, 1),
                    (4, 1, 4, 4, 20, 0), (5, 1, 3, 2, 10, 1)}
    assert counts == {'profiles': 18384, ('finite', True): 536,
                      ('finite', False): 7, ('real', True): 24, ('real', False): 5}
    print("Counts", counts)
    print("Repeated", sorted(repeated), "imaginary", sorted(imaginary))
    print("Distinct", sorted(real))


if __name__ == "__main__":
    preliminary()
    spectra()
    print("No conductor-five three-pair profile remains after the categorical exclusions.")
