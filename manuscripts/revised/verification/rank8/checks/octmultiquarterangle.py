"""A simultaneous norm bound outside induction."""
from fractions import Fraction as Q
from octmultifivepairbound import bound, lists, upper_energy


def check(r, v, lo, rows, target):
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
        weights = {i: (lam, -s*a)
                   for i, (s, a) in enumerate(zip(sigma, theta)) if s}
        b = bound(data, (), [()], x, y, t, 0, u, weights)
        b += lam*sum(s*(s-1)*a*a for s, a in zip(sigma, theta))/8
        b += lam*target/64
        assert b > max(upper_energy(z)+t*z for z in (lo, hi)) + eps
        lo = hi
    assert lo == Q(1, 7)


def run():
    if not __debug__:
        raise SystemExit("Assertions required")
    hi = Q(1, 7)
    base = (881585, 666667, 853699, 934611, 1337000, 877377, 1366574)
    check(-112, 256, Q(13, 100), [
        (hi, (18129801, 3959930, 5492344, 36843767,
              884559, 666667, 856204, 931663, 1337000, 875199, 1366574))
    ], Q(56, 1000))
    mid = Q(1312, 10**4)
    check(-80, 256, Q(1259, 10**4), [
        (mid, (26796667, 7891698, 10993432, 36873092, *base)),
        (hi, (10641710, 5788617, 5053513, 16949997,
              897021, 674142, 857900, 924532, 1331073, 877377, 1347420))
    ], Q(106, 1000))
    check(-80, 224, Q(13, 100), [
        (hi, (11712376, 6058002, 5492344, 18421883, *base))
    ], Q(72, 1000))
    print("Conductor 120. The simultaneous norm bounds are 56, 106 and 72 per thousand.")


if __name__ == "__main__":
    run()
