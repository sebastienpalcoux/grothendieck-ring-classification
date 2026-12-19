"""Two unitary near-group inputs for the pointed centralizer."""

from exact import algebra


def near(m):
    root, radical = algebra(3)
    w = root(5)
    z = 1 + 2 * (w + w**4)
    d = (5 + 3*z)/2
    b0 = (z-3)/2
    assert z*z == 5 and d*b0 == -z
    g = range(5)
    a = [w**(2*m*j*j % 5) for j in g]
    if m == 1:
        c = -w**0
        b = [b0] + [w**(-j*j % 5) for j in range(1, 5)]
    else:
        r = radical(-3, True)
        c = (r-1)/2
        e = z*r*b0 * (w**2-w**3) * (5+z)/20
        assert 2*e*(w**3-w**2) == z*r*b0
        x, y = (2*e-1)/4, (-2*e-1)/4
        t = radical(x*x-1, True)
        v = (3+z)*e/4
        assert v*v == (x*x-1)*(y*y-1)
        u = t*(y*y-1)*(3-z)*e*(5+2*z)*4/15
        assert t*u == v
        b = [b0, w**3*(x+t), w**2*(y+u), w**2*(y-u), w**3*(x-t)]
    assert c*c.bar() == 1 and sum(a)*c**3 == z
    for h in g:
        assert a[h] == a[-h] and a[h]*a[h].bar() == 1
        assert b[h].bar() == a[h]*b[-h]
        assert d*b[h]*b[h].bar() == d-5*(h == 0)
        assert sum(w**(m*h*i % 5)*b[i] for i in g) == z*c*a[h]*b[h]
        for k in g:
            assert a[h]*a[k] == a[(h+k)%5]*w**(m*h*k % 5)
            lhs = sum(b[(i+h)%5]*b[(i+k)%5]*b[i].bar() for i in g)
            assert lhs == z*w**(-m*h*k % 5)*b[h]*b[k] + c*z*b0
    print("C5+5, m =", m, ": 5 Fourier and 25 cubic identities")


def run():
    for m in (1, 2):
        near(m)


if __name__ == "__main__":
    run()
