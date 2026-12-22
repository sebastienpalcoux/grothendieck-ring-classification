"""Joint error bounds for (2,3) in rational arithmetic."""
from octmultipairlimits import DATA, LO, HI, T
from octmultifivepairbound import MODE, COND, Q, sign, ROOT, lower_root, upper_energy

WITNESS = (
    (83472433, 9168432, 29248059, 2738870, 80514585, 86782837, 70659299, 79615273, 104668324, 160208607, 114523609),
    (72947179, 6512559, 20775104, 1945439, 80515521, 86784994, 70660445, 79613396, 104667795, 160208607, 114522871),
)


def upper(weights, witness):
    """Weight the squared norms, with the shifted estimate at eight."""
    x, y, h, l, *r = (Q(t, 10**8) for t in witness)
    assert l >= 0 and len(r) == 7 and min(weights) >= 0
    sigma = (0, Q(4, 3), 2, 2, 1, Q(4, 3), 1, 1)
    s = [a*b for a, b in zip(sigma, weights)]
    value = x+y+h+l*sum(2*t-t*t for t in r)
    for i, w, rows in DATA:
        assert w >= 0
        k, d = MODE[i], COND[i]
        X = x-2*s[k]*T[k]-l*sum(t*t*sign(k, g) for g, t in enumerate(r, 1))
        Y = y+2*l*sum(t*sign(k, g) for g, t in enumerate(r, 1))

        def ray(p, q, z):
            f = X*p+Y*q+h*z
            u = lower_root(d)+(Q(1, ROOT) if f < 0 else 0)
            return (f*u-(k != 2)*weights[k]*p*p)/d

        value += w*min(ray(*row) for row in rows)
    value -= 8*max(l*upper_energy(z)+h*z for z in (LO, HI))
    return -value+weights[2]*Q(1, 36)+sum(t*t*v for t, v in zip(T, s))


def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    for j, cap in enumerate((209, 585)):
        assert upper((0, 1, 1, 1, j, 1, 1, 1), WITNESS[j]) < Q(cap, 10**5)-Q(1, 10**7)


def run():
    verify()
    print("Conductor 120. Joint squared errors below .00209 and .00585 at (2,3).")


if __name__ == "__main__":
    run()
