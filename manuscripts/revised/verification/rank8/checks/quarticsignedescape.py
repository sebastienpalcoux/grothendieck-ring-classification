"""Small signed pair, beta=1. Outward rational interval tests for the supplement."""
from functools import cache
from itertools import product
from math import gcd, isqrt

R = 10**12                       # numerator scale throughout
E = R // 10**8                   # relaxation in the Fourier inequalities
X, Y = R // 10**7, R // 1000     # errors at a large quadratic codegree
start = ((3*R//10, 57*R//100), (0, 448*R//1000),
         (R//5, 57*R//100), (R//50, 57*R//100))  # t, Q, Z, J


def mul(a, b):
    return a*b//R


def div(a, b):
    assert b > 0
    return a*R//b


def sq(a):
    return mul(a, a)


def root(a):
    return isqrt(a*R)


@cache
def rt(d):
    return root(d*R)


def dist(a, b):
    return max(0, a, -b)


def product_range(a, b, c, d):
    v = (mul(a, c), mul(a, d), mul(b, c), mul(b, d))
    return min(v), max(v)+1


def fields():
    for d, b, c in ((8, 12, 24), (12, 8, 24), (5, 8, 40),
                    (8, 5, 40), (5, 12, 60)):
        yield d, b, c
        yield d, c, b
    yield from ((8, 16, 16), (5, 15, 15), (5, 20, 20), (5, 40, 40))


def bands(K, cell):
    """Return Q and the cooriented p-bands at d,b,c, then Omega."""
    d, b, c = K
    (t, T), (q, Q), (z, Z), (j, J) = cell[:4]
    if j >= T or z >= T or mul(sq(Z)+1, R+4*T) < sq(t)-E:
        return
    q = max(q, R-2*T, 2*t-R)
    if T < R//2:
        q = max(q, 4*T+div(R, T)-4*R, 6*sq(T)-7*T+2*R)
    d0, d1 = t-2*J, T-2*j
    P = dist(d0, d1)
    Q = min(Q, div(2*R, rt(d))-t-(2 if d == 5 else 1)*mul(rt(d), sq(P))+E)
    if q > Q or d*max(sq(q), sq(t)) > R*gcd(d, 4)+E:
        return

    def cap(g):
        if g*sq(z) > R*gcd(g, 4)+E:
            return -1
        v = gcd(g, 2)*R
        if g % 2 == 0:
            v = min(v, 2*R-mul(rt(g), z))
        return root((v+E)//g+1)+1

    f, h = cap(b), cap(c)
    if min(f, h) < 0:
        return
    # y and u are lower bounds on the large q entries, w..W encloses p_i.
    y = max(R//50000, (t-Z)//2-1)
    u = (t+z)//2-1
    s = 2*R                       # upper bound on 1+r
    if b == 40 and c != b:
        v = min(570*R, div(t+Z, t-Z)+E if t > Z else 570*R)
        s = R+v//1400+1
    w = div(mul(y, t-J+mul(R+mul(j-1, 2*R-s), div(u, Z))), T)
    W = T-j
    if b == c:
        if f < j:
            return
        v = root(2+sq(f)-sq(j))+1
        w, W = max(w, (t-J-v)//2), min(W, (T-j+v)//2+1)
    else:
        w = max(w, (t-f)//2, (t-2*J-h)//2)
        W = min(W, (T+f)//2+1, (T-2*j+h)//2+1)
    for _ in range(6):
        if w > W or W <= 0:
            return
        W = min(W, T-j-div(mul(t, u), mul(s, J)+1+div(mul(T, W)+1, y)+1))
    if w > W:
        return
    if b == c:
        p = root(sq(j)+sq(dist(2*w-T+j, 2*W-t+J)))
        B = C = p, f
    else:
        B = max(-f, t-2*W), min(f, T-2*w)
        C = max(-h, t-2*J-2*W), min(h, T-2*j-2*w)
    if B[0] > B[1] or C[0] > C[1]:
        return
    low = max((2*z-div(2*R, rt(g))+mul(rt(g), sq(dist(*I)))-E
               for g, I in ((b, B), (c, C)) if g % 2 == 0), default=-R)
    return q, Q, ((d0, d1), B, C), low


def quartic(K, t, T, q, Q, P, low):
    v = (11*R-7*T-4*Q)//4
    for i, g in enumerate(K):
        l = t+q if not i else low
        l += 3*(-P[i][1] if i and K[1] == K[2] else P[i][0])//4
        a = 41*R//(8*g)-sq(max(0, l))+E
        if a < 0:
            return False
        v -= root(a)+1
    return v <= 4*R//100


def constant(t, T, q, Q):
    """Intervals for W,C,2W+C,2W-C from the two groups of size two."""
    a = root(max(0, (Q-sq(dist(2*t-R, 2*T-R)))//2+1))+1
    b = root(2*mul(Q, R-Q)+2)+1
    w, W = max(0, (R-T-a)//4), min((R-t)//2+1, (R-t+a)//4+1)
    c, C = (R-Q-b)//4, (R-q+b)//4+1
    H, K = Q+2*T-R, R+Q-2*t
    assert 0 <= min(H, K) <= max(H, K) <= R
    h, k = (root(2*mul(v, 2*R-v)+2)+1 for v in (H, K))
    return w, W, c, C, (2*R-H-h)//4, (3*R-2*t-q+h)//4+1, \
        (R+q-2*T-k)//4, (K+k)//4+1


def harmonic(g, f, p, L, y):
    """Upper bounds on W, |C|, |W+C|, |W-C|."""
    a = min(gcd(g, 2)*R//g-sq(p), gcd(g, 4)*R//g-sq(f))
    b = gcd(g, 4)*R//g-sq(y)
    h = 4*R//g-sq(max(0, L))-2*sq(p)
    if min(a, b, h) < -E:
        return
    # L bounds the plus combination. At the distinguished mode t+q
    # need not bound the modulus of the difference. Drop its square.
    k = (9 if g == 5 else 4)*R//g - 2*sq(p)
    return (root((a+E)//8)+X, root((b+E)//8)+Y,
            root((h+E)//8)+X+Y, root((k+E)//8)+X+Y)


def narrow(U, V):
    w, W, c, C, u, v, l, h = U
    a, b, m, n = V
    W, c, C = min(W, a), max(c, -b), min(C, b)
    # Every lower affine bound on C must be below each upper bound.
    for r, i in ((0, c), (-1, -m), (1, -n), (-2, u), (2, -h)):
        for s, j in ((0, C), (-1, m), (1, n), (-2, v), (2, -l)):
            if r > s:
                W = min(W, (j-i)//(r-s)+1)
            elif r < s:
                w = max(w, (i-j)//(s-r))
            elif i > j:
                return
    if w > W:
        return
    c, C = max(c, -m-W, w-n, u-2*W, 2*w-h), min(C, m-w, W+n, v-2*w, 2*W-l)
    if c <= C:
        return w, W, c, C


def joint(g, Z, I, L, M):
    """Matrix estimate on the signed dimension and pair difference."""
    w, W, c, C = M
    d, D = max(0, w-X), W+X
    l, h = d+c-Y, D+C+Y
    e, p = 2 if g == 5 else 1, dist(*I)
    a = 4*R//g-2*e*sq(p)-sq(max(0, L))-8*sq(dist(l, h))+E
    b = 4*R//(e*g)-2*sq(p)-16*sq(d)+E
    if min(a, b) < 0:
        return False
    u, U = product_range(d, D, l, h)
    v, V = product_range(L, 2*Z-L, *I)
    return mul(a, b)+E >= 2*sq(dist(8*u+v, 8*U+V))


@cache
def values(h, m):
    """Sum of indicator values on m labels of integer codegree h."""
    if h % 2:
        return (m,)
    return tuple(k for k in range(-m*h, m*h+1, 2)
                 if 16*k*k+(h*m-4*k)**2 <= 4*m*h*h and k*k <= 8*m*h)


@cache
def rational(g):
    masses = set()
    for h in range(4, 14):
        for k in range(h, 501):
            if h != k and not any(isqrt(n)**2 == n for n in
                                   (h*k, h*k*(2 if g == 8 else 5))):
                continue
            a = R//h+R//k
            if a < 145*R//1000-2:
                continue
            if h == k:
                B = (v*R//h for v in values(h, 2))
            else:
                B = (u*R//h+v*R//k for u, v in product(values(h, 1), values(k, 1)))
            masses.update((a, b) for b in B if 2*a+b >= 8*R//10-6)
    return sorted(masses)


def other_pair(K, g, cell, q, Q, P, M):
    (t, T), _, (z, Z) = cell[:3]
    w, W, c, C = M
    m = max(0, (R-T)//2-W)
    # Lower bounds on the squared relative displacement in tenths.
    for i, h in enumerate(K):
        a = {5: 2, 8: 5, 40: 9}[h]
        if h == 5 and m > R//14+2:
            a = 5
            for j in range(1, 7):
                v = R//(2*j)
                if m-2 <= v <= (R-t)//2-w+2:
                    if j % 2 == 0 or (R-Q)//2-C-2 <= v <= (R-q)//2-c+2:
                        a = 2
        n = 8*(a*sq(m)//10+(sq(max(0, w-X)) if h == g else 0))
        if n+sq(dist(*P[i])) > gcd(h, 2)*R//h+E:
            continue
        if n+sq(z if i else t) <= gcd(h, 4)*R//h+E:
            return True
    return False


def check(K, g, mode, cell, rows):
    A = bands(K, cell)
    if A is None:
        return
    (t, T), _, (z, Z) = cell[:3]
    q, Q, P, low = A
    if g is None:
        return quartic(K, t, T, q, Q, P, low)
    i = K.index(g)
    I = P[i]
    V = harmonic(g, z if i else t, dist(*I), low if i else t+q, 0 if i else q)
    if V is None:
        return
    U = constant(t, T, q, Q)
    w, W, c, C = U[:4]
    if mode == 'pair':
        x, y = cell[4]
        w, W = max(w, x), min(W, y)
    M = narrow((w, W, c, C)+U[4:], V)
    if M is None:
        return
    if mode == 'simple':
        return True
    if mode == 'pair':
        return joint(g, Z, I, low, M) and other_pair(K, g, cell, q, Q, P, M)
    new = []
    w, W, c, C = M
    for a, b in rows:
        B = (max(w, (R-T-a)//2-1), min(W, (R-t-a)//2+1),
             max(c, (R-Q-b)//2-1), min(C, (R-q-b)//2+1))
        if B[0] > B[1] or B[2] > B[3]:
            continue
        M = narrow(B+U[4:], V)
        if M and joint(g, Z, I, low, M):
            new.append((a, b))
    return new


def cells(K, g=None, mode='simple'):
    rows = rational(g) if mode == 'rational' else True
    cell = start+(((0, 18*R//100),) if mode == 'pair' else ())
    stack, count = [(cell, rows)], 0
    while stack:
        cell, rows = stack.pop()
        count += 1
        ok = check(K, g, mode, cell, rows)
        if not ok:
            continue
        i = max(range(len(cell)), key=lambda k: cell[k][1]-cell[k][0])
        a, b = cell[i]
        if b-a < R//100000:
            raise ArithmeticError((K, g, mode, cell))
        h = (a+b)//2
        for interval in ((a, h), (h, b)):
            stack.append((cell[:i]+(interval,)+cell[i+1:], ok))
    return count


def run():
    counts = [0]*4
    special = {((8, 40, 5), 5), ((5, 8, 40), 8), ((5, 40, 8), 8)}
    for K in fields():
        if K[1] != 15:               # faithful 15 is done directly in the text
            counts[0] += cells(K)
        for g in K if K[1] != K[2] else K[:1]:
            if (K, g) in special:
                counts[2] += cells(K, g, 'rational')
                counts[3] += cells(K, g, 'pair')
            else:
                counts[1] += cells(K, g)
    print('signed complement interval cells', counts)


if __name__ == '__main__':
    run()
