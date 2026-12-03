"""Check the six quartic third-indicator inequalities using rational arithmetic."""
from fractions import Fraction as F
from math import isqrt

SCALE = 10**8
LAYERS = [(F(1), F(1)), (F(-1, 2), F(1)), (F(0), F(-1))]


def sqrt_floor(x):
    return F(isqrt((SCALE**2 * x.numerator) // x.denominator), SCALE)


def norm2(z):
    return z[0]**2 + z[1]**2


def lower(t, w, h):
    """A lower bound for sum(t[j]*t_j+w[j]*w_j)+h*W."""
    t2 = t[0]-t[1]+t[2]-t[3]
    w2 = w[0]-w[1]+w[2]-w[3]
    t1 = (t[0]-t[2], t[1]-t[3])
    w1 = (w[0]-w[2], w[1]-w[3])
    l2 = max((a*c*t2-b*c*w2-a*d*h)**2/5
             for a,b in LAYERS for c,d in [(1,1),(F(-1,3),1),(0,1)])
    l1 = max(max(norm2((a*t1[0]-b*w1[1], a*t1[1]+b*w1[0]))/15,
                 (a*h)**2/5) for a,b in LAYERS)
    return (F(3,20)*(sum(t)+sum(w)+h)
            -(sqrt_floor(l2)+F(1,SCALE))/4
            -(sqrt_floor(l1)+F(1,SCALE))/2)


def verify():
    t0 = F(1,10**20)
    w0 = F(3,10**10)
    epsilon = F(1,10**6)
    l,m = F(145,100),F(94,100)
    wbound = lower([l,0,0,0], [m,0,0,0], 1)-l*t0-m*w0
    assert wbound > F(154,1000)
    assert F(7)/F(8,100)/10**10 < epsilon
    records = [
        (152,158,213,49,65,2154,1511,1226),
        (158,164,198,56,68,1844,1320,1052),
        (164,170,183,64,71,1545,1139,886),
        (170,176,167,66,77,1205,928,676),
        (176,185,153,67,84,771,527,281),
        (185,202,135,74,90,489,427,190),
    ]
    assert F(records[0][0],1000) < wbound
    assert all(x[1] == y[0] for x,y in zip(records,records[1:]))
    assert F(1,5)+epsilon < F(records[-1][1],1000)
    for left,right,r1,r2,r3,l,m,h in records:
        lo,hi = F(left,1000),F(right,1000)
        r = [F(k,100) for k in (r1,r2,r3)]
        l,m,h = [F(k,100) for k in (l,m,h)]
        variance = lower([l]+[-x*x for x in r], [m]+[2*x for x in r], h)
        variance -= l*t0+m*w0+h*hi
        upper = F(28,5)-variance
        x = lo-epsilon
        lower_sum = (1-t0)*(1+12*x+8*sqrt_floor(x*(1-4*x)))
        assert lower_sum-upper > F(1,100)
        print(f'{left:3d}..{right:3d}: lower / upper in units of 1/10000',
              (10000*lower_sum).__floor__(), (10000*upper).__ceil__())


if __name__ == '__main__':
    verify()
