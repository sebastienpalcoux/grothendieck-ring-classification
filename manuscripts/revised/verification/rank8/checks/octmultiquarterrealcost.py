"""An angular comparison for signatures four and five."""
from fractions import Fraction as Q
from octmultifivepairbound import bound, lists, upper_energy


def check(r, v, lo, rows):
    data = list(lists(tuple(Q(i, 256) for i in
                (128+v//2, 128, 128, 256, 0, 192, 64, 192, 64, 192, 64,
                 192, 64, 0, v, 0, r))))
    a, b, c, d, e = (Q(i, 100) for i in (74, 472, 395, 190, 140))
    s = Q(37712, 10**4)
    assert s*s < Q(128, 9)
    gap = (2*d/3 + 1/(32*a) + (1+e)**2/(16*b) + e**2/(48*c)
           + 1/(48*d))
    eps = Q(1, 10**7)
    assert bound(data, (), [()], 3, 0, 1) > lo + eps
    for hi, coeff in rows:
        x, y, t, lam, *u = (Q(i, 10**6) for i in coeff)
        assert lo < hi and lam > 0 and len(u) == 7
        weights = {}
        extra = Q(0)
        for i, w, sigma, theta, h in (
                (6, a, 1, Q(210,1000), 0),
                (1, b, 1, Q(129,1000), 0),
                (3, c, Q(4,3), Q(119,1000), 1+2*e/3)):
            z = -sigma*theta - Q(h,16)/w
            weights[i] = (w*lam,z)
            extra += w*(z*z - sigma*theta**2)
        value = bound(data, (2,), [()], x, y, t, (Q(1,3)+s*d)*lam/8, u, weights)
        value += lam*extra/8 - lam*gap/64
        assert value > max(upper_energy(z)+t*z for z in (lo, hi)) + eps
        lo = hi
    assert lo == Q(1, 7)


def run():
    if not __debug__:
        raise SystemExit("Assertions required")
    top = Q(1,7)
    check(-80, 256, Q(1259,10**4), [
        (Q(1312,10**4), (127201066667, 73309341423, 22323260099, 100000000000,
            881585, 680643, 869933, 934552, 1336928, 863709, 1342862)),
        (top, (28716059, 23803272, 5053513, 22905401,
            892491, 672608, 869933, 934611, 1324198, 871426, 1342788))
    ])
    check(-112, 256, Q(13,100), [
        (top, (15043036, 3684874, 5492344, 7787883,
            848815, 679516, 839609, 947841, 1316433, 901638, 1366574))
    ])
    check(-80, 224, Q(13,100), [
        (top, (30520242, 24506009, 5492344, 24313761,
            882116, 680242, 869933, 916627, 1314696, 877377, 1365894))
    ])
    print("Conductor 120. The bound combining signatures four and five holds.")


if __name__ == "__main__":
    run()
