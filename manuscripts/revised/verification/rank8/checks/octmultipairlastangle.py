"""Angular exclusion for a group missing both odd induction blocks."""
from itertools import product

from octmultipairlimits import (
    Q, DATA, T, LO, HI, COND, MODE, upper_energy, lower_root, sign, ROOT,
)


WITNESS = (
    1663348952, 178052522, 578445348, 54167240, 80779069, 85559427,
    70964521, 79815577, 105176663, 158610584, 114991211,
)


def rays():
    # The cost at conductor five uses the Weyl coordinates at three and five.
    for i, mass, rows in DATA:
        k = MODE[i]
        if k == 4:
            continue
        w = {1: 27, 3: 42}.get(k, 0)
        yield i, mass, [(p, q, z, w*p*p) for p, q, z in rows]
    for x, mass in ((1, Q(1, 24)), (Q(-1, 2), Q(23, 24))):
        rows = []
        three = ((1, 1), (Q(-1, 3), 1), (0, Q(-1, 2)))
        for (j, k), a, w in product(three, (1, -1), (1, Q(-1, 7))):
            u = a*w
            p, q, z = x*j*u, -j*u, -x*k*u
            f = p+Q(8+19*j-7*a, 40)
            rows.append((p, q, z, 14*f*f))
        yield MODE.index(4), mass, rows


def upper():
    x, y, h, l, *r = (Q(t, 10**8) for t in WITNESS)
    assert l >= 0 and len(r) == 7
    value = x+y+h+l*sum(2*t-t*t for t in r)
    s = (0, 36, 34, 84, 0, 0, 0, 0)
    for i, mass, rows in rays():
        assert mass >= 0
        k, d = MODE[i], COND[i]
        X = x-2*s[k]*T[k]-l*sum(t*t*sign(k, g) for g, t in enumerate(r, 1))
        Y = y+2*l*sum(t*sign(k, g) for g, t in enumerate(r, 1))

        def ray(p, q, z, penalty):
            f = X*p+Y*q+h*z
            radical = lower_root(d)+(Q(1, ROOT) if f < 0 else 0)
            return (f*radical-penalty)/d

        value += mass*min(ray(*row) for row in rows)
    value -= 8*max(l*upper_energy(z)+h*z for z in (LO, HI))
    return -value+Q(17, 36)+sum(t*t*v for t, v in zip(T, s))


def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    assert upper() < Q(451, 10**4)-Q(1, 10**7)
    rhs = Q(451, 10**4)+Q(1, 162)+Q(1, 68)+Q(1, 224)+Q(1, 56)
    assert rhs < Q(884, 10000) < Q(922, 10000) < Q(1644, 10**4)-1/(4*lower_root(12))


def run():
    verify()
    print("Conductor 120. The final (2,3) angular cost is below .0451.")


if __name__ == '__main__':
    run()
