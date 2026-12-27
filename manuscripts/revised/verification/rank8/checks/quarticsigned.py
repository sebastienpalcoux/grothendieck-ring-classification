"""A signed matrix complement in degree four. All tests are integral."""
# Optional independent calculation for the subcase r=b/2 even, r>=6, A<=26.
# See quarticsignedgrid.py for the general case without these restrictions.
from math import isqrt


def candidates():
    # A,B,C,D are the positive elementary symmetric functions.
    for A in range(5, 27):
        for D in range(1, (A**4-1)//256+1):
            if A**4 % D:
                continue
            for B in range(1, (3*A*A-1)//8+1):
                if B**4 % (D*D):
                    continue
                # P(T) = (T-l)^4 modulo r.
                h = 3*A*A - 8*B
                for r in range(6, h+1, 2):
                    if h % r:
                        continue
                    for l in range(1, r):
                        y = 1000*(r-l) - (250*(r-1)-177*r)*A
                        if y <= 0:
                            break
                        if (A-4*l) % r or (B-6*l*l) % r or (D-l**4) % r:
                            continue
                        for C in range(4*l**3 % r, (A**3-1)//16+1, r):
                            if C**4 % (D**3) or 9*A*C >= 4*B*B or 8*B*D >= 3*C*C:
                                continue
                            yield A, B, C, D, y, 531*r


def two_roots(A, B, C, D, y, z):
    # At least two positive roots of z^4 P(y/z-X).
    terms = [1, A*z-4*y, 6*y*y-3*A*y*z+B*z*z,
             -4*y**3+3*A*y*y*z-2*B*y*z*z+C*z**3,
             y**4-A*y**3*z+B*y*y*z*z-C*y*z**3+D*z**4]
    signs = [v > 0 for v in terms if v]
    return sum(a != b for a, b in zip(signs, signs[1:])) >= 2


def check():
    counts = [0]*4
    for A, B, C, D, y, z in candidates():
        counts[0] += 1
        if not two_roots(A, B, C, D, y, z):
            continue
        # Resolvent X^3-B X^2+p X-q.
        p, q = A*C-4*D, (A*A-4*B)*D+C*C
        disc = B*B*p*p - 4*p**3 - 4*B**3*q - 27*q*q + 18*B*p*q
        if p <= 0 or q <= 0 or disc <= 0:
            continue
        counts[1] += 1
        roots = [u for u in range(1, B) if u*((u-B)*u+p) == q]
        if not roots:
            continue
        counts[2] += 1
        if len(roots) == 1:
            u = roots[0]
            v = A*A-4*(B-u) or u*u-4*D
            if v <= 0 or isqrt(disc*v)**2 != disc*v:
                continue
        counts[3] += 1
    return counts


def run():
    counts = check()
    print("Signed quartic matrix block, coefficient tests", counts)
    assert counts == [2348, 60, 40, 0]


if __name__ == '__main__':
    run()
