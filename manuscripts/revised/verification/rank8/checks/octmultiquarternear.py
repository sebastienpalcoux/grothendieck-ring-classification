"""A lower bound at five and the contact cost at twelve."""
from fractions import Fraction as Q
from octmultifivepairbound import (COND, MODE, ROOT, bound, lists, lower_root,
                                    sign, upper_energy)

def run():
    if not __debug__:
        raise SystemExit("Assertions required")
    data = list(lists(tuple(Q(i, 256) for i in
                  (256,128,128,256,0,192,64,192,64,192,64,192,64,0,256,0,-112))))
    lo = Q(1305598, 10**7)
    assert bound(data, (), [()], 3, 0, 1) > lo + Q(1, 10**7)
    x, y, t, v, *r = (Q(i, 10**6) for i in
        (8734204, 3693435, 5289089, 4966316,
         868006, 666667, 841467, 962051, 1318294, 898955, 1346623))
    b = x+y+t+sum(2*j-j*j for j in r)
    for i, mass, rays in data:
        h, d = MODE[i], COND[i]
        a = x+v*(h == 4)-sum(j*j*sign(g,h) for g,j in enumerate(r,1))
        c = y+sum(2*j*sign(g,h) for g,j in enumerate(r,1))
        f = min(a*p+c*w+t*z for p,w,z in rays)
        b += mass*f*(lower_root(d)+Q(f<0, ROOT))/d
    b -= 8*max(upper_energy(z)+t*z for z in (lo, Q(1,7)))
    assert b+v*Q(219,1000) > Q(1,10**7)
    print("Conductor 120. The quarter estimate at five is strictly above -219/1000.")

if __name__ == '__main__':
    run()
