"""Norm forms in the second quartic orbit. Needs PARI/GP on PATH."""

import ast
import subprocess
from itertools import product


def run():
    # Work at level eight first. The weights represent 1, i, -1, -i.
    chi = [0,1,0,1,0,-1,0,-1]
    for theta in (1,-1):
        sums = [[0,0],[0,0]]
        for a,b in product(range(8), repeat=2):
            c = (1-a*b)%8
            phase = (-theta*(a+b))%4
            sums[bool(c)][phase%2] += (-1)**(phase//2)*chi[c if c else b]
        assert sums == [[0,0],[-8,0]]
    print("Second orbit: the two local sums at 8 are 0 and -8")
    # Norm of 6y+6x sqrt(2)-2ay sqrt(3)-y sqrt(6).
    # Five evaluations check the homogeneous quartic identity.
    for a in (0,1):
        for x in range(5):
            u = 36+72*x*x-12*a*a-6
            v = 72*x-12*a
            assert u*u-2*v*v == 36*(144*x**4-(168+48*a)*x*x+96*a*x+25-24*a)
    # Flag 1 requests an unconditional certificate for the number
    # field calculations. Collect all four complete solution lists.
    gp = """for(a=0,1,P=144*x^4-(168+48*a)*x^2+96*a*x+25-24*a;T=thueinit(P,1);print(thue(T,1));print(thue(T,9)))
"""
    out = subprocess.run(["gp","-fq"], input=gp, text=True,
                         capture_output=True, check=True)
    if out.stderr:
        raise ValueError(out.stderr)
    solutions = [sorted(ast.literal_eval(s)) for s in out.stdout.splitlines()]
    assert solutions == [[[-1,-1],[-1,1],[1,-1],[1,1]],[],[[0,-1],[0,1]],[]]
    print("Second orbit: Thue solutions for (a,N) = (0,1), (0,9), (1,1), (1,9)")
    print(solutions)



if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
