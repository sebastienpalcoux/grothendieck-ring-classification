"""Endpoint estimates for the last profile of (2,3), valuation seven."""
from octmultifivepairbound import (
    MODE, COND, Q, lists, sign, lower_root, ROOT, upper_energy, bound,
)

PROFILE = tuple(Q(t, 256) for t in (
    256, 192, 64, 192, 64, 128, 128, 256, 0, 128, 128, 256, 0, 0, 256, 0, -112,
))
DATA = list(lists(PROFILE))
LO = Q(12851, 10**5)
HI = Q(1297, 10**4)
T = tuple(Q(t, 10**6) for t in (
    0, 216506, 117851, 102062, 217355, 96825, 158114, 91287,
))
WITNESS = (
    (49172660, 65737036, 124056652, 20602331, 80661114, 85153364, 69272846, 82582393, 104403563, 156966889, 115791831),
    (32093508, 37058404, 115982052, 11283733, 80815036, 86449595, 70201458, 80725861, 104402081, 158487892, 115015659),
    (177072794, 19449967, 62045529, 5810117, 80515514, 86784978, 70660437, 79613410, 104667799, 160208607, 114522877),
    (55970565, 4729268, 14907120, 1395944, 80983040, 87852585, 71229791, 78668059, 104401220, 160208607, 114154469),
    (178453917, 19600834, 62532675, 5855735, 80417881, 86776559, 70810647, 79620735, 104757108, 160208607, 114364342),
    (178452434, 19599371, 62530885, 5855567, 80415724, 86772440, 70809054, 79624318, 104758461, 160208607, 114365131),
)


def lower(j, modes=(), *, linear=(), square=(), pair=False, hi=HI):
    """A lower bound, using tangents for all squared Fourier coefficients."""
    x, y, h, l, *r = (Q(t, 10**8) for t in WITNESS[j])
    assert l >= 0 and LO <= hi <= Q(1, 7)
    dz = -int(j < 2)
    a = {k: 2*T[k] for k in (*modes, *square)}
    value = -sum(T[k]**2 for k in (*modes, *square))
    for k in linear:
        a[k] = 1
    if pair:
        a[2] = a[3] = t = T[2]+T[3]
        value -= t*t/2
    value += x+y+h+l*sum(2*t-t*t for t in r)
    for i, w, rows in DATA:
        assert w >= 0
        k, d = MODE[i], COND[i]
        X = x-a.get(k, 0)-l*sum(t*t*sign(k, g) for g, t in enumerate(r, 1))
        Y = y+2*l*sum(t*sign(k, g) for g, t in enumerate(r, 1))

        def ray(p, q, z):
            f = X*p+Y*q+(h+dz)*z
            u = lower_root(d)+(Q(1, ROOT) if f < 0 else 0)
            return (f*u-(k in modes)*p*p)/d

        value += w*min(ray(*row) for row in rows)
    return value-8*max(l*upper_energy(z)+h*z for z in (LO, hi))


def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    eps = Q(1, 10**7)
    assert bound(DATA, [], [], Q(3), Q(0), Q(1)) > LO+eps
    mid = Q(131, 10**3)
    assert lower(0, hi=Q(1, 7)) > 1-8*mid+eps
    assert lower(1, hi=mid) > 1-8*HI+eps
    R = (4, 5, 6, 7)
    assert lower(2, linear=(2,)) > Q(1134, 10000)+eps
    assert lower(4, linear=(3,)) > Q(975, 10000)+eps
    assert lower(5, linear=(2, 3)) > Q(2154, 10000)+eps
    assert lower(3, R) > -Q(856, 100000)+eps
    assert lower(3, R, square=(2,)) > Q(53, 10000)+eps
    assert lower(3, R, square=(3,)) > Q(18, 10000)+eps
    assert lower(3, (1, *R), pair=True) > eps


def run():
    verify()
    print("Conductor 120. Nine endpoint estimates on the last profile of (2,3).")


if __name__ == "__main__":
    run()
