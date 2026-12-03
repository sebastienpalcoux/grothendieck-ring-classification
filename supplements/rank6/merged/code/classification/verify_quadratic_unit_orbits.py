"""Exact one-pair discriminant and height-residue test by a finite unit orbit."""
from fractions import Fraction as F
from math import gcd, isqrt


def admissible_parities(s, Q, residue, trace):
    """Return (n parity, first exponent l, period modulus) for each success.

    The field's least totally positive unit greater than one has integral
    trace ``trace``. Its n-th power is D/D', with n=2*l+parity.
    The deformation height k satisfies k/(s*Q) in residue + Z.
    """
    step=s*Q
    p,q=step.numerator,step.denominator
    integral_residue=p*residue
    if integral_residue.denominator!=1:
        return []
    k0=int(integral_residue)*pow(q,-1,p)%p
    answers=[]
    for parity,square in enumerate((s*(trace*trace-4)/Q,s*(trace-2)/Q)):
        h,d=isqrt(square.numerator),isqrt(square.denominator)
        if h*h!=square.numerator or d*d!=square.denominator:
            continue
        divisor=gcd(h,d*p)
        if d*k0%divisor:
            continue
        modulus=d*p//divisor
        target=(d*k0//divisor)*pow(h//divisor,-1,modulus)%modulus
        first=(0,1%modulus)
        old,new=first
        l=0
        while True:
            height=new+old if parity else old
            if height%modulus==target:
                answers.append((parity,l,modulus))
                break
            old,new=new,(trace*new-old)%modulus
            l+=1
            if (old,new)==first:
                break
    return answers


def run():
    examples=[((3,4,8,128),218,(F(7992,11881),F(3889,11881))),
              ((3,4,8,200),86,(F(1312,1849),F(537,1849))),
              ((3,4,13,13),41,(F(465,1681),F(1216,1681)))]
    for p,Q,residues in examples:
        s=1-sum(F(1,i) for i in p)
        assert all(not admissible_parities(s,Q,r,4) for r in residues)
    s=1-sum(F(1,i) for i in (3,4,11,11))
    assert admissible_parities(s,341,F(407,961),4)==[(0,40,10571)]
    print('Six empty quadratic height orbits and one nonempty control verified.')

if __name__=='__main__':
    run()
