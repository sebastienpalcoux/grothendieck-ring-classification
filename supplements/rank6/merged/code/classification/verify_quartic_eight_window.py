"""The cyclic-quartic (8,8) packet between one and six million."""
from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt


def multiply(a, b):
    """Coordinates in the integral basis 1, phi of Q(sqrt(5))."""
    u, v = a
    x, y = b
    return u*x+v*y, u*y+v*x+v*y


def norm(a):
    x, y = a
    return x*x+x*y-y*y


def conjugate(a):
    x, y = a
    return x+y, -y


def sign(a):
    u, v = a
    c = 2*u+v
    if c == 0:
        return (v > 0)-(v < 0)
    if (c > 0) == (v >= 0):
        return (c > 0)-(c < 0)
    k = c*c-5*v*v
    return ((k > 0)-(k < 0))*((c > 0)-(c < 0))


def greater(a, n):
    return sign((a[0]-n,a[1])) > 0


def first_true(predicate):
    low, high = -1, 1
    while predicate(low):
        low *= 2
    while not predicate(high):
        high *= 2
    while high-low > 1:
        mid = (high+low)//2
        if predicate(mid):
            high = mid
        else:
            low = mid
    return high


def verify():
    try:
        from verify_quartic_harmonics import mode_bound, sqrt_upper
    except ImportError:
        from r9_verify_quartic_harmonics import mode_bound, sqrt_upper
    cap = 6*10**6
    t, w = Q(1,cap), Q(13,4)
    ub = mode_bound(5,-1,w,1)+2*mode_bound(15,0,w,w)-w*(Q(3,4)-4*t)
    assert ub+4*(t+sqrt_upper(5*t)) < Q(1,2)
    assert (Q(3,4)-sqrt_upper(Q(1,5)))/2-Q(1,10**6) > Q(1,7)
    assert Q(3,8)-sqrt_upper(Q(1,30))-Q(1,10**6) > Q(1,6)
    zmax = isqrt(cap*7*36//5)
    possible_z = {k*j*j for k in (1,3,5,15) for j in range(1,isqrt(zmax//k)+1)
                  if k*j*j % 64 == 0}
    counts = Counter()
    for z in sorted(possible_z):
        pair_product = (2*z,z)  # z sqrt(5) phi^k, initially k=1
        while not greater(pair_product, 7*cap):
            u,v = pair_product
            conjugate_product, n = conjugate(pair_product), norm(pair_product)
            pair_product = multiply(pair_product,(1,1))  # multiply by phi^2
            if not greater(conjugate_product,1) or greater(conjugate_product,36):
                continue
            if not greater((u,v),10**6):
                continue
            counts['products'] += 1
            a,b = 2*u+v,u-2*v
            g = gcd(a,b)
            if 3*n % (4*g):
                continue
            a,b,target = a//g,b//g,3*n//(4*g)
            y = target*pow(b,-1,a) % a
            x = (target-b*y)//a
            def line(j):
                return x+b*j,y-a*j
            low = first_true(lambda j: greater(conjugate(line(j)),1))
            high = first_true(lambda j: greater(conjugate(line(j)),12))
            for j in range(low,high):
                pair_sum = line(j)
                c,d = multiply(pair_sum,pair_sum)
                disc = c-4*u,d-4*v
                if not greater(disc,0) or not greater(conjugate(disc),0):
                    continue
                counts['positive'] += 1
                disc_norm = norm(disc)
                if disc_norm % 5 or isqrt(disc_norm//5)**2 != disc_norm//5:
                    continue
                counts['squareclass'] += 1
                def value(m):
                    return m*m-m*pair_sum[0]+u, v-m*pair_sum[1]
                if (sign(value(10**6)) < 0 and sign(value(cap)) >= 0
                    and sign(value(1)) > 0 and sign(value(7)) < 0
                    and sign(conjugate(value(6))) > 0):
                    counts['height'] += 1
    assert counts == {'products':59, 'positive':622308, 'squareclass':16}, counts
    print('Verified all paired integral sums and the empty (8,8) window.')


if __name__ == '__main__':
    verify()
