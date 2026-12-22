"""A weighted norm bound for the first, fourth and fifth modes."""
from fractions import Fraction as Q
from octmultifivepairbound import bound, lists, upper_energy


def check(r, v, lo, rows, second):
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
        if second:
            a, d = Q(19, 10), Q(29, 25)
            w = [a, d, 0, d, d, d, d]
            c = [Q(-1, 2), 0, 1, 0, 1, 0, 0]
            target = -(1/(32*a) + 1/(8*d))
        else:
            w = [Q(7, 4), 3, 0, 2, 2, 2, 1]
            c = [0]*7
            target = Q(127, 1000)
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
        (top, (16535277, 3746174, 5492344, 19267770, 869935, 666667, 843181, 955605, 1323801, 894053, 1352494))
    ], False)
    check(-80, 256, Q(1259, 10**4), [
        (Q(1312, 10**4), (33974210, 14813215, 10993432, 36873092, 900904, 666667, 869933, 916117, 1337000, 863666, 1366574)),
        (top, (14899114, 9952482, 5053513, 16949997, 900904, 666667, 869933, 934611, 1314696, 877377, 1342788))
    ], False)
    check(-80, 224, Q(13, 100), [
        (top, (16126543, 10122886, 5492344, 18421883, 900904, 666667, 869933, 934611, 1314696, 877377, 1342788))
    ], False)
    check(-112, 256, Q(13, 100), [
        (top, (16445155, 3910831, 5492344, 18906925, 880183, 666667, 852303, 935553, 1337000, 878424, 1366574))
    ], True)
    check(-80, 256, Q(1259, 10**4), [
        (Q(1312, 10**4), (29607292, 10446297, 10993432, 31787148, 900904, 666667, 869933, 916117, 1337000, 863666, 1366574)),
        (top, (12401366, 7500935, 5053513, 14612066, 900904, 680643, 853699, 916117, 1337000, 877377, 1342788))
    ], True)
    check(-80, 224, Q(13, 100), [
        (top, (13518304, 7560849, 5492344, 15880934, 900904, 680643, 853699, 916117, 1337000, 877377, 1342788))
    ], True)
    print("Conductor 120. The two weighted estimates at the quarter masses hold.")


if __name__ == "__main__":
    run()
