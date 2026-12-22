"""Signed transfer at three for the final order of valuation six at conductor 60."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
from oct60base import units, algebra, Y, pi, mul, roots, signature, phi


def inputs():
    data = list(units)+[(i,)+v for i,v in algebra().items()]
    real = list(roots())
    m = signature((-5,)+tuple(2*t for t in phi[1:]),real)
    assert m.bit_count() == 4
    out = ([],[])
    for i in range(256):
        a = (1,)
        for j,u in enumerate(units+(Y,)):
            if i>>j&1:
                a = mul(a,u)
        # pi has residue one at three.
        b = (1,)
        for _ in range(40):
            b = tuple(t%3 for t in mul(b,a,(-1,0,1,0,1)))
        if b != (2,0,0,0):
            continue
        for e in (0,1):
            z = signature(mul(a,pi) if e else a,real)
            if all(z&s and (255^z)&s for s in [m,255^m]):
                assert len(a)==8 and max(map(abs,a))<2**31
                out[e].append(a)
    assert list(map(len,out)) == [100,100]
    return ''.join(' '.join(map(str,row))+'\n' for row in data+out[0]+out[1])


def run():
    if not __debug__:
        raise SystemExit("Use Python without -O or PYTHONOPTIMIZE")
    text = inputs()
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"sixend"
        execute([os.environ.get("CXX","c++"),"-O3","-std=c++17",
                 str(Path(__file__).with_suffix(".cc")),"-o",str(exe)],check=True)
        out = execute([str(exe)],input=text,text=True,stdout=PIPE,check=True)
    assert [tuple(map(int,line.split())) for line in out.stdout.splitlines()] == [
        (0,0,20,16,32,256,0), (0,1,300,96,0), (0,2,0,0,0), (0,3,0,0,0),
        (1,0,8,2,0), (1,2,24,6,0), (1,4,0,0,0)]
    print("Conductor 60, valuation six. Both codes have 32 targets. No signed orbit survives.")


if __name__ == "__main__":
    run()
