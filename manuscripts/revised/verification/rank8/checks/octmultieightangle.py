"""Angular test on the two orbits of four at the pair (8,24)."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from octmultifivepairbound import COND, MODE, sign, ROOT, lower_root, upper_energy

# Row of the nine-profile table, lower bound on 4w,
# upper bounds on 8m4,8m5. These eight regions are excluded.
regions = (
    (3, -4, 8, 8), (6, -4, 8, 8),
    (4, -3, 8, 8), (4, -4, 7, 8),
    (5, -1, 8, 8), (5, -4, 6, 8),
    (5, -3, 7, 7), (5, -2, 8, 6),
)
# Scale 1000. First x,y,h,v and seven tangencies, then
# u4,a4,b4,u5,a5,c5 and the two coefficients on Hs.
coefficients = (
    (2153,854,1113,109,643,1179,735,902,742,2154,951,678,-364,-53,129,-500,0,20,-16),
    (2285,1015,1191,117,620,1070,680,1001,793,2137,982,712,-376,-65,136,-500,-27,55,-31),
    (1812,485,777,76,616,1194,771,896,709,2165,980,664,-396,-44,193,-475,-224,13,-21),
    (1679,373,658,64,624,1215,764,882,715,2165,970,637,-414,-28,173,-500,-128,0,-23),
    (1780,0,0,0,0,0,0,0,0,0,0,817,-487,0,158,-415,-312,0,0),
    (1277,0,0,0,0,0,0,0,0,0,0,617,-463,0,146,-500,-57,7,15),
    (1464,0,0,0,0,0,0,0,0,0,0,695,-471,0,152,-471,-152,0,0),
    (1629,0,0,0,0,0,0,0,0,0,0,764,-476,0,152,-453,-240,0,3),
)


def by_level(n):
    """List x,y,H with the masses on each dyadic level."""
    t = Q(7, 8)
    r = Q(-1, 8) if n == 3 else Q(-1, 4)
    x8 = Q((-1, 0, 1, 0)[n-3], 4)
    y8 = Q(-1, 4) if n == 6 else Q(-1, 2)
    for l, d in zip(MODE, COND):
        if d == 5:
            yield l, d, (t+2*r)/3, [(1, 1, 0)]
            yield l, d, 2*(t-r)/3, [(Q(-1, 2), 1, 0)]
            yield l, d, 1-t, [(0, -1, 0)]
        elif d == 8:
            for e in (1, -1):
                yield l, d, (Q(1, 2) + e*x8)/2, [(e, 0, 1)]
                yield l, d, (Q(1, 2) + e*y8)/2, [(0, e, -1)]
        else:
            b = Q(d in (60, 24), 2)
            yield l, d, 1-b, [(1, 0, 1), (-1, 0, 1)]
            if b:
                yield l, d, b, [(0, 1, -1), (0, -1, -1)]


def divided(t, d):
    """Lower endpoint of t/sqrt(d)."""
    return t*(lower_root(d) + (Q(1, ROOT) if t < 0 else 0))/d


def minimum(region, args):
    n, w, m4, m5 = region
    x, y, h, v, *extra = args
    r = extra[:7]
    u4, a4, b4, u5, a5, c5, c2, c3 = extra[7:]
    assert v >= 0 and c5 <= 0
    z = x+y+h+v*sum(2*t-t*t for t in r)
    if u4 or u5:
        assert u4 > 0 and u5 > 0
        z -= m4/(8*20*u4) + m5/(8*240*u5)
        z += divided(-c5*w/4, 60)
    else:
        assert not (a4 or b4 or a5 or c5)
    for l, d, mass, level in by_level(n):
        assert mass >= 0
        three = ((1, 1), (Q(-1, 3), 1), (0, Q(-1, 2)))
        if d % 3 == 0:
            three = ((1, 0), (-1, 0), (0, Q(3, 2)), (0, Q(-3, 2)))
        five = (1, -1) if d % 5 == 0 else (1, Q(-1, 5))
        a = x - v*sum(sign(l, g)*t*t for g, t in enumerate(r, 1))
        if u4 and l in (2, 3):
            a -= 1
        b = y + 2*v*sum(sign(l, g)*t for g, t in enumerate(r, 1))
        values = []
        for (X, Y, H), (j, k), s, f in product(level, three, five, (1, Q(-1, 7))):
            P = X*j*s*f
            R = Y*j*s*f*(-1 if d == 5 else 2*sign(l, 5))
            Z = X*k*s*f*(-1 if d in (5, 8) else 1)
            cost = divided(a*P + b*R + h*Z, d)
            if l == 4:
                cost -= u4*(P-a4-b4*s)**2
            if l == 5:
                cost -= u5*(P-a5-c5*H)**2
            if l in (2, 3):
                cost += (c2 if l == 2 else c3)*H*s
            values.append(cost)
        z += mass*min(values)
    return z


def certificates():
    lo = Q(115, 1000)
    assert len(coefficients) == len(regions)
    for region, row in zip(regions, coefficients):
        n = region[0]
        a = [Q(0)]*19
        a[0:3] = (Q(3), Q(0), Q(1)) if n in (4, 5) else (Q(3, 2), Q(3, 4), Q(1))
        if n == 6:
            a[-2] = Q(-59, 1000)
        assert minimum(region, a) > 8*lo + Q(1, 1000)
        a = [Q(k, 1000) for k in row]
        m = minimum(region, a)
        for z in (lo, Q(1, 7)):
            assert m > 8*(a[2]*z + a[3]*upper_energy(z)) + Q(1, 2000)


def check(output):
    import octmultieightshort
    lines = output.splitlines()
    octmultieightshort.check('\n'.join(lines[:5]))
    assert lines[5:] == ['At24 16 1']


def verify():
    import os
    from subprocess import run as execute, PIPE
    from tempfile import TemporaryDirectory
    import octmultisparse
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    source = Path(__file__).resolve().with_suffix('.cc')
    path = octmultisparse.records(2)
    with TemporaryDirectory() as d:
        exe = Path(d)/source.stem
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(source), "-o", str(exe)], check=True)
        result = execute([str(exe), str(path)], cwd=source.parent,
                         text=True, stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print("Conductor 120. Checked eight angular exclusions at (8,24).")


if __name__ == '__main__':
    run()
