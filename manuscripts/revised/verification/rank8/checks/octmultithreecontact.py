"""Contact at three and the two mixed patterns including twenty-four."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import octmultimixed
from fractions import Fraction as Q
from itertools import product
from octmultifivepairbound import lower_root, ROOT


def bound(y, r1, r2, r3, r4, r5, r6, x):
    def rad(a, d):
        return (lower_root(d)+(Q(1,ROOT) if a<0 else 0))*a/d

    def M(c, t):
        return min(rad(c*j*h,8)+j*t
                   for j,h in product([1,Q(-1,3)], [1,Q(-1,5)]))

    v=1+y+sum(rad(-a,d) for a,d in zip((r1,r2,r3,r4,r5,r6),(12,60,24,120,40,5)))
    v+=x*M(1,-y/2)+(Q(1,2)-x)*M(-1,-y/2)+M(-2*y,y/2)/2
    return v


def angles():
    assert bound(Q(1),1,1,Q(3,2),1,1,Q(5,4),Q(1,4))>Q(465,10**5)
    assert bound(Q(1,4),Q(7,8),Q(1,2),1,Q(3,4),1,Q(3,4),Q(3,8))>Q(6809,10**6)


def check(output):
    assert output.splitlines()==[
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Input 1520 4',
        'Count 864 260000 194400 14400',
        'Count 456 97504 67728 0',
        'Left 200 12 4'],output


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    angles()
    src=Path(__file__).resolve().with_suffix(".cc")
    with TemporaryDirectory() as folder:
        exe=Path(folder)/src.stem
        execute([os.environ.get("CXX","c++"),"-std=c++17","-O3",
                 str(src),"-o",str(exe)],check=True)
        p=execute([str(exe),str(octmultimixed.records())],cwd=src.parent,
                  stdout=PIPE,text=True,check=True)
        check(p.stdout)
    print("Conductor 120. The two patterns with masses at eight, twenty-four and sixty exclude 1320 lifts.")


if __name__=="__main__":
    run()
