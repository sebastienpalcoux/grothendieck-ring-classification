"""Two half masses with matching parity at eight and sixty, q=32."""
from fractions import Fraction as Q
from pathlib import Path
import os
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import octmultiquarters
from functools import lru_cache
from octmultifivepairbound import lists, MODE, COND, lower_root, ROOT


def bounds():
    def minimum(c, d):
        if not isinstance(c, Q):
            c=Q(c)
        return c*(lower_root(d)+(Q(1,ROOT) if c<0 else 0))/d

    def corner(c,d):
        return min(j*d + minimum(h*j*c,8)
                   for j in (-Q(1,3),1) for h in (-Q(1,5),1))

    for b,c in ((8,8),(12,0)):
        v=[Q(x,32) for x in (32,32-b,b,16-c,c,16,16,32,0,32,0,32,0,-16,32,8,-16)]
        a=v[3]
        v[3]=1-v[4]
        entries=list(lists(v))
        assert entries[2][0]==1
        entries[2]=(1,a,entries[2][2])
        x,y=14,1
        Z=(x+y+Q(3,8)*corner(x,-Q(1,2))+Q(1,8)*corner(-x,-Q(1,2))
           +Q(1,2)*corner(-2*y,Q(1,2)))
        for i,mass,items in entries:
            if i!=2:
                Z+=mass*min(minimum(x*p+y*q,COND[i])for p,q,_ in items)
        assert Z>Q('.034')
        for k,data in ((4,(1578,1399,-789,-323,-2188)),(7,(1654,0,-827,-323,-827) if b==8 else (1692,0,-846,-645,-846))):
            if k==4 and b!=8:continue
            x,y,r,s,t=[Q(g,10000) for g in data]
            h,m,e=(1,Q(1,20),0) if k==4 else (Q(6,5),Q(1,120),Q(1,1600))
            W={2:r,5:h*s,k:t}
            Z=x+y-r*r-h*(s*s+a/60)-t*t-m-e
            for i,mass,items in entries:
                u=x+2*W.get(MODE[i],0)
                Z+=mass*min(minimum(u*p+y*q,COND[i])for p,q,_ in items)
            assert Z>Q('.00025')


SOURCE = Path(__file__).resolve().with_suffix(".cc")


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Valuation 12 8 9072',
        'Valuation 16 10 8136',
        'Valuation 18 10 324',
        'Rows 7524 216 144',
        'Groups 1368 216 1512 432 936',
        'Left 19340 213 73 41',
    ], output


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    bounds()
    src = octmultiquarters.records()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / SOURCE.stem
    dst = Path(folder.name) / "signed.txt"
    execute([os.environ.get("CXX","c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    check(p.stdout)
    with dst.open() as data:
        assert sum(1 for line in data)==19340
    return folder, dst


def records():
    return _data()[1]


def run():
    records()
    print("Conductor 120. The parity and moment tests at eight and sixty exclude 17532 signed lifts.")


if __name__ == "__main__":
    run()
