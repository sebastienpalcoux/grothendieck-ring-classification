"""Rational separation of the two Weyl contacts and the conjugate signs."""
from fractions import Fraction as Q
from octmultifivepairbound import lists, sign, lower_root, MODE, COND, ROOT, upper_energy
from octmultiwavebound import ROWS as PREVIOUS


# Profile number, test number, x,y,t,w,c, and seven tangencies, scale 10^6.
ROWS = (
    (0, 0, 7571026, 3273436, 2357023, 300394, 952113, 1327600, 563958, 426533, 1357148, 1133311, 1318488, 992994),
    (0, 1, 10246113, 5784473, 5755507, 733519, 684401, 1393043, 586869, 416107, 1384986, 1184117, 1288585, 940260),
    (0, 2, 6476541, 2756955, 2085889, 265839, 791549, 1327600, 563958, 426533, 1397712, 1157330, 1286800, 972798),
    (1, 0, 7938137, 896895, 2550902, 329070, 0, 1362772, 485168, 485168, 1235425, 1235425, 1131707, 1131707),
    (1, 1, 10652271, 4216140, 5033435, 649320, 924128, 1435725, 502780, 484036, 1249851, 1272618, 1110344, 1084086),
    (1, 2, 6544124, 748317, 2110190, 272218, 0, 1374483, 487305, 487305, 1247370, 1247370, 1118969, 1118969),
    (2, 0, 20010833, 8444588, 9812945, 1250624, 1733219, 1388978, 546905, 445121, 953538, 1493916, 951117, 1303462),
    (2, 1, 10386475, 5573375, 5758578, 733910, 815681, 1457555, 569625, 434261, 940650, 1539027, 948771, 1257807),
    (2, 2, 20008080, 8443197, 9811456, 1250435, 1732975, 1388957, 546898, 445124, 953543, 1493904, 951117, 1303476),
)
TARGETS = (Q(48, 100), Q(71, 100), Q(3, 2))


def lower(h, case, x, y, t, w, c, r):
    a = (Q(1, 4), Q(3, 8), Q(1, 2))[h]
    b = (Q(1, 2), Q(3, 8), Q(0))[h]
    profile = (1,1-a,a,1-b,b,1,0,1,0,Q(1,2),Q(1,2),Q(1,2),Q(1,2),0,1,0,Q(-1,2))
    val = x + y + t + w*sum(2*z-z*z for z in r) - c*Q(9,10) - TARGETS[case]
    count = 0
    for i, mass, rays in lists(tuple(map(Q, profile))):
        if not mass:
            continue
        d, m = COND[i], MODE[i]
        A = x - w*sum(z*z*sign(m,g) for g,z in enumerate(r,1))
        B = y + 2*w*sum(z*sign(m,g) for g,z in enumerate(r,1))
        values = []
        for l, (p, q, z) in enumerate(rays):
            f = A*p + B*q + t*z
            val0 = f*(lower_root(d)+(Q(1,ROOT) if f < 0 else 0))/d
            if d == 24:
                val0 -= c*(p+Q(q,2))
            if case == 0 and d == 8:
                assert len(rays)==6 and rays[0][0]==(-1)**count
                val0 -= (-1)**count*(1,Q(-1,3),0)[l//2]
            if case == 2 and d in (8,40):
                val0 -= p
            if case == 1 and d == 40:
                # The first sign is the product of the signs at two and five.
                assert len(rays) == 6 and abs(rays[0][0]) == 1
                product = rays[0][0]*(-1)**l
                alt = -f*(lower_root(d)+(Q(1,ROOT) if f > 0 else 0))/(7*d)
                val0 = min(val0,alt) - product
            values.append(val0)
        val += mass*min(values)
        if d == 8:
            count += 1
    assert count == 2
    return val


def verify():
    assert [(a,b) for a,b,*_ in ROWS] == [(a,b) for a in range(3) for b in range(3)]
    for h,case,*row in ROWS:
        x,y,t,w,c,*r = (Q(v,10**6) for v in row)
        assert w >= 0 and c >= 0 and len(r)==7
        old = PREVIOUS[2*h]
        assert old[:5] == [(4,8,0,-8,16),(6,6,0,-8,16),(8,0,0,-8,16)][h]
        lo = Q(old[7],10000)
        val = lower(h,case,x,y,t,w,c,r)
        margin = min(val-8*(t*z+w*upper_energy(z)) for z in (lo,Q(1,7)))
        assert margin > Q(1,1000), (h,case,float(margin))


if __name__ == "__main__":
    verify()
