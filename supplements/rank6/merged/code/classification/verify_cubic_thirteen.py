"""Rational cubic moment certificates for conductors seven, nine, and thirteen."""
from fractions import Fraction as Q

from verify_sextic_harmonics import harmonic_bound, sqrt_upper


def main():
    t = Q(1, 10**6)
    cases = [
        (Q(1, 3), Q(1, 2), Q(17, 10), Q(8, 5), Q(19, 1000)),
        (Q(13, 28), Q(3, 14), Q(7, 10), Q(11, 10), Q(8, 1000)),
        (Q(11, 20), Q(3, 10), Q(7, 10), Q(11, 10), Q(1, 10)),
        (Q(1, 2), Q(1, 2), Q(17, 10), Q(8, 5), Q(1, 5)),
    ]
    for s,q,u,y,lower in cases:
        B,F = harmonic_bound(13,Q(-1, 2),1/u,y/u,13)
        assert F > 0
        lhs = (s-3*t+u*(q-3*t))/2-3*u*sqrt_upper(3*t)/2
        rhs = u*(B-F*((s-3*t)/2)**2)
        assert lhs-rhs > lower
    low = [(Q(19,28), Q(4,7), Q(1), Q(1), Q(18,100)),
           (Q(3,4)-Q(2,31), Q(1,8), Q(23,40), Q(27,40), Q(1,100)),
           (Q(25,36), Q(1,2)-(1+sqrt_upper(51))/18, Q(2,5), Q(1,2), Q(3,1000))]
    for s,q,u,y,lower in low:
        B,F = harmonic_bound(7,Q(-1, 2),1/u,y/u,7)
        assert F > 0
        lhs = (s-3*t+u*(q-3*t))/2-3*u*sqrt_upper(3*t)/2
        rhs = u*(B-F*((s-3*t)/2)**2)
        assert lhs-rhs > lower
    for c,p,y,lower in [(7,7,Q(11,8),Q(93,100)), (9,3,Q(21,4),Q(26,100))]:
        s,q,u = Q(3,8), Q(1), Q(10)
        B,F = harmonic_bound(c,Q(-1,2),1/u,y/u,p)
        assert F > 0
        lhs = (s-3*t+u*(q-3*t))/2-3*u*sqrt_upper(3*t)/2
        rhs = u*(B-F*((s-3*t)/2)**2)
        assert lhs-rhs > lower
    print("Verified the conductor-13, imaginary-codegree, and Gaussian-eight margins.")


if __name__ == "__main__":
    main()
