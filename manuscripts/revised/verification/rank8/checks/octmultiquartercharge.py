"""A weighted bound on the support of type six."""
from fractions import Fraction as Q
from octmultifivepairbound import bound, lists, upper_energy


def check(r, v, lo, rows):
    data = list(lists(tuple(Q(i, 256) for i in
                (128+v//2, 128, 128, 256, 0, 192, 64, 192, 64, 192, 64,
                 192, 64, 0, v, 0, r))))
    eps = Q(1, 10**7)
    assert bound(data, (), [()], 3, 0, 1) > lo + eps
    for hi, coeff in rows:
        x, y, t, lam, *u = (Q(i, 10**6) for i in coeff)
        assert lo < hi and lam > 0 and len(u) == 7
        theta = [Q(w, 1000) for w in (144, 129, 0, 119, 153, 68, 210)]
        sigma = [2, 1, 0, Q(4, 3), Q(4, 3), Q(4, 3), 1]
        w = [2, 3, 0, 3, 1, 3, 1]
        c = [-1, 0, 1, Q(2, 3), 1, 0, 0]
        target = -sum(Q(1, n) for n in (32, 16, 48, 144))
        weights = {}
        extra = Q(0)
        for i, wi in enumerate(w):
            if wi:
                q = -sigma[i]*theta[i]-Q(c[i], 16)/wi
                weights[i] = (wi*lam, q)
                extra += wi*(q*q-sigma[i]*theta[i]**2)
        b = bound(data, (2,), [()], x, y, t, c[2]*lam/8, u, weights)
        b += lam*extra/8 + lam*target/64
        assert b > max(upper_energy(z)+t*z for z in (lo, hi)) + eps
        lo = hi
    assert lo == Q(1, 7)


def run():
    if not __debug__:
        raise SystemExit("Assertions required")
    top = Q(1, 7)
    check(-112, 256, Q(13, 100), [
        (top, (16382982, 3784421, 5492344, 18807709, 872313, 666667, 845296, 950936, 1326863, 890417, 1355759))
    ])
    check(-80, 256, Q(1259, 10**4), [
        (Q(1312, 10**4), (34674799, 15513804, 10993432, 36873092, 900904, 666667, 869933, 916117, 1337000, 863666, 1366574)),
        (top, (14899114, 9952482, 5053513, 16949997, 900904, 666667, 869933, 934611, 1314696, 877377, 1342788))
    ])
    check(-80, 224, Q(13, 100), [
        (top, (16126543, 10122886, 5492344, 18421883, 900904, 666667, 869933, 934611, 1314696, 877377, 1342788))
    ])
    print("Conductor 120. The residual support bound at forty holds.")


if __name__ == "__main__":
    run()
