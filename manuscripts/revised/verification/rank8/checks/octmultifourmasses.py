"""Conductor 120. Four positive masses at order sixteen, j=2."""
import octmultihalfentry


# The power basis of Z[zeta_8], with 2-adic units inverted.
M = 1 << 16
ONE = (1, 0, 0, 0)
ZERO = (0, 0, 0, 0)


def add(u, v):
    return tuple((x+y) % M for x, y in zip(u, v))


def scale(u, k):
    return tuple(k*x % M for x in u)


def mul(u, v):
    a, b, c, d = u
    e, f, g, h = v
    return ((a*e-b*h-c*g-d*f) % M, (a*f+b*e-c*h-d*g) % M,
            (a*g+b*f+c*e-d*h) % M, (a*h+b*g+c*f+d*e) % M)


def invert(u):
    x = ONE
    for _ in range(7):
        x = mul(x, add(scale(ONE, 2), scale(mul(x, u), -1)))
    assert mul(x, u) == ONE
    return x


def val(u):
    # Repeated division by 1-zeta_8. We need only valuations below 20.
    for e in range(20):
        v = mul(u, (1, 1, 1, 1))
        if any(a % 2 for a in v):
            return e
        u = tuple(a//2 for a in v)
    return 20


def sign(l, g):
    return (-1)**bin(l & g).count("1")


def N(g):
    return 16*(g == 0) - (sign(1,g)+sign(5,g))//2 - 2*sign(2,g) - sign(6,g)


def column(u, g):
    # 128 C_{0,A_g}, divided by 1+i.
    a, b, c, d, e, f, r = [sign(l,g)*h//16384
                            for l,h in zip((1,5,2,6,3,7,4),u[60:67])]
    z = (16+4*r, c+d+e+f, 2*(a+b), -c-d+e+f)
    w = mul(z, (1,0,-1,0))
    assert all(not (a % 2) for a in w)
    return tuple(a//2 for a in w)


def check(u, E):
    assert u[26:28] == [8192,8192]
    assert u[40:53] == [65536,45056,12288,45056,12288,32768,32768,
                        49152,16384,65536,0,65536,0]
    assert u[25] == 0 and u[59] == 65536 and u[66] == -32768
    assert u[67] == abs(u[65]) == 65536 and abs(u[64]) in (0,65536)
    assert all(a % 16384 == 0 for a in u[60:67])
    c = [column(u, g) for g in range(8)]
    inv = [invert(a) for a in c]

    def L(g, h):
        return mul(c[g ^ h], inv[g])

    for a in range(8):
        assert min(val(add(L(a, h), scale(L(a ^ 3, h), -1))) for h in range(8)) == 16
    f = [add(ONE, L(g, 3)) for g in range(8)]
    if not u[64]:
        assert [5*E[1][i]-2*E[3][i]+E[7][i] for i in range(8)] == [0,5,0,-1,0,0,0,0]
        for a, b in [(0,128), (4,0)]:
            w = ZERO
            for j in range(8):
                w = add(w, scale(f[j], N(j)*N(j^a)))
            assert scale(w, M//256) == scale(ONE, b*(M//256))
        return 0

    assert all(val(z) == 14 for z in f)
    for j in range(8):
        assert scale(mul(f[j], f[j^3]), M//256) == scale(ONE, M//2)
    z = 0
    for j in range(8):
        h = L(j, 1)
        z += N(j)**2 * (mul(h,h)[0]-8*h[1]-1)
    assert z % 128 == 64
    return 1


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    counts = [0,0]
    n = 0
    with octmultihalfentry.records().open() as data:
        for line in data:
            row = list(map(int,line.split()))
            assert len(row) == 134
            n += 1
            u = row[1:69]
            if not u[26]:
                continue
            E = [row[i:i+8] for i in range(69,133,8)]
            counts[check(u,E)] += 1
    assert (n, counts) == (2908, [144,288])
    print("Conductor 120. Four positive masses at order sixteen exclude 432 lifts, in two sets of 144 and 288.")


if __name__ == "__main__":
    run()
