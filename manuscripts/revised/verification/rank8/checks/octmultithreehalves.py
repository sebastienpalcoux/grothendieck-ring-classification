"""Three half masses, and the last projection count at valuation 13/2."""
from fractions import Fraction as Q
from math import isqrt
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

import octmultimixed


def bounds():
    # Strict upper approximations to 1/sqrt(d), avoiding floating point.
    def r(d):
        return Q(isqrt(10**32//d)+1,10**16)
    p = (3*r(12)/4+r(8)/4+r(24)+r(5)/2+r(60)/2+r(40)+r(120)/2)
    assert p-1+Q(1,10**9) < Q(".000933")
    y = r(12)/2+r(8)+r(120)+r(5)
    assert y-1+Q(1,10**9) < Q(".0364")
    assert 80*r(8)*Q(".000933") < Q(".027")
    assert 40*r(8)*Q(".0364")/7 < Q(".074")
    for j in (Q(-1,3),Q(1)):
        for h in (Q(-1,5),Q(1)):
            assert j+Q(1,3) <= 10*(j*h+Q(1,3))
            assert 7*(1-j) <= 10*(1-j*h)
    assert Q(1,2)-Q(".027")/7-Q(".074") > Q(".42")
    assert Q(1,2)-Q(".027")-Q(".074") == Q(".399")
    assert Q(3,8)-3*Q(".027")/4-Q(".074")/4 > Q(".336")
    assert (1+2*Q(".42"))/3-Q(".42")**2 < Q(".44")
    assert 1-Q(".399")**2/Q(".44") < Q(".64")
    assert Q(7,16)-Q(".336")**2/Q(".44") < Q(".181")
    assert 801+6129+1414+4439+11+1357 == 14151


def check(output):
    assert output.splitlines()==[
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Input 1520 200 4 6',
        'Counts 44012 157320 131720 66888 1064',
    ],output


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    bounds()
    source=Path(__file__).resolve().with_suffix(".cc")
    with TemporaryDirectory() as folder:
        exe=Path(folder)/source.stem
        execute([os.environ.get("CXX","c++"),"-std=c++17","-O3",
                 str(source),"-o",str(exe)],check=True)
        p=execute([str(exe),str(octmultimixed.records())],cwd=source.parent,
                  stdout=PIPE,text=True,check=True)
        check(p.stdout)
    print("Conductor 120. The three half masses are impossible. Excluded valuation 13/2.")


if __name__=="__main__":
    run()
