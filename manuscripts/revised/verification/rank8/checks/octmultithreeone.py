"""Rational bounds in the case of valuation one at three."""
from fractions import Fraction as Q
from math import isqrt


def root(x):
    x = Q(x)
    scale = 10**18
    n = isqrt((x.numerator*scale**2)//x.denominator)
    return Q(n, scale), Q(n+1, scale)


modes = ((12,1), (60,5), (8,2), (40,6), (24,3), (120,7), (5,4))
third = Q(-1,3)
lower, upper = Q(12068,100000), Q(1,7)
zero = (0,)*7
rows = (
    # Objective, endpoints, common denominator, x,y,t,w, seven tangencies.
    ('z', lower, upper, 4, (6,3,4,0), zero),
    ('b', lower, upper, 8, (2,1,0,0), zero),
    ('-', lower, Q(1224,10000), 100, (48,24,45,0), zero),
    ('-', Q(1224,10000), Q(128,1000), 500, (254,127,165,13),
     (94,567,526,513,449,691,726)),
    ('-', Q(128,1000), upper, 100, (100,53,23,6),
     (31,105,100,104,99,132,137)),
    ('+', lower, upper, 200, (78,55,77,9), (150,143,143,252,252,218,218)),
    ('n', lower, Q(13,100), 250, (82,43,89,7), (62,271,253,269,250,325,341)),
    ('n', Q(13,100), upper, 100, (70,40,28,5), (45,90,90,116,116,120,120)),
)


def evaluate(row):
    name, lo, hi, denominator, pars, tangencies = row
    x, y, t, w = (Q(k,denominator) for k in pars)
    r = [Q(k,denominator) for k in tangencies]
    total = x+y+t+w*sum(2*h-h*h for h in r)
    for d,m in modes:
        s = [1-2*(bin(g&m).count('1')%2) for g in range(1,8)]
        A = x-w*sum(h*h*z for h,z in zip(r,s))
        B = y+2*w*sum(h*z for h,z in zip(r,s))
        C = t
        if d == 8 and name in ('+','-'):
            u = Q(1 if name=='+' else -1,4)
            A, C = A+u, C-u
        # A single lower bound for each term, allowing both endpoints for sqrt(5).
        def value(gamma):
            a, c = A, C
            if d == 40:
                h = {'b':Q(1,4), 'n':Q(-1,4), 'z':0}.get(name,-1/(2*gamma))
                a, c = a+h, c+h
            if d == 5:
                return -max(abs(a-c-B),abs(-(a-c)/2-B),abs(B))
            if d % 3 == 0:
                return -max(abs(a),2*abs(B))
            eps = -1 if d == 8 else 1
            return -sum(max(abs(j*a+eps*c),2*abs(j*B)) for j in (1,third))/2
        total += min(value(h) for h in root(5))/root(d)[0]
    if name == 'z':
        return total/8
    def energy(z):
        return 7-30*z-12*root(z*(1-6*z))[0]
    return total-8*max(w*energy(z)+t*z for z in (lo,hi))


def run():
    if not __debug__:
        raise SystemExit('Assertions are required')
    targets = {'z':lower, 'b':Q(-1,25), 'n':Q(303,10000), '+':0, '-':0}
    for row in rows:
        assert evaluate(row) > targets[row[0]]+Q(1,10**6)
    def bound(eight,forty,five):
        return sum((eight if d==8 else forty if d==40 else five if d==5 else 1)
                   /root(d)[0] for d,_ in modes)
    assert max(bound(-2*third,-2*third,1),
               bound(1,-2*third,-2*third),bound(-2*third,1,-2*third)) < Q(1502,1000)
    assert max(bound(-third,-third,1),
               bound(1,-2*third,-2*third),bound(-2*third,1,-2*third),
               bound(Q(8,15),-2*third,1)) < Q(149,100)
    print('Conductor 120. Eight bounds exclude valuation one at three.')


if __name__ == '__main__':
    run()
