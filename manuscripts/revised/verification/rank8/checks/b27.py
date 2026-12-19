"""Verify the construction independently of the classification search.

GP constructs the tensor from the cells alone.  Here we compare its 512
structure constants with character inversion in the cubic calculation.
"""
from ast import literal_eval
from pathlib import Path
from subprocess import run as execute, DEVNULL, PIPE
from cubicsmall import candidates


def run():
    proc=execute(['gp','-fq','-s','512M',str(Path(__file__).with_suffix('.gp'))],
                 stdin=DEVNULL, stdout=PIPE, stderr=PIPE, text=True, check=True)
    assert not proc.stderr,proc.stderr
    lines=proc.stdout.splitlines()
    assert len(lines)==3 and lines[2]=='B27 ok'
    sizes=literal_eval(lines[0])
    assert sizes==[14,456,288,218,174,84,84,54,28,108,444,292,212,212]
    R=literal_eval(lines[1])
    T=dict(candidates())['pair']
    assert R==[[list(v) for v in a] for a in T]
    print("B27: duality, unitarity and 14 cyclic decompositions over Q(zeta_7)")
    print("Fiber totals",sizes)
    print("All 512 even coefficients agree with character inversion.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
