"""Matching two local supports at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairmixed as prior
import octmultisplit

from fractions import Fraction as Q
from octmultifivepairbound import MODE, COND, bound, lists, sign, upper_energy
from octmultieightangle import divided

PROFILES = ((8, 16, -14, 28), (8, 24, -10, 32),
            (16, 0, -14, 32), (16, 0, -14, 28))

def data(a, b, r, v):
    u = tuple(j for k in (a,b,0,0,16,16) for j in (32-k,k))
    return list(lists(tuple(Q(x,32) for x in ((32+v)//2,*u,0,v,0,r))))

def lower(rows,x,y,t,u,rates):
    f = x+y+t+sum(2*v-v*v for v in rates)-u*Q(4,5)
    for i, w, rays in rows:
        l = MODE[i]
        a = x-sum(v*v*sign(l,g) for g,v in enumerate(rates,1))
        b = y+2*sum(v*sign(l,g) for g,v in enumerate(rates,1))
        f += w*min(divided(a*p+b*q+t*z,COND[i])-(u*(p+Q(q,2)) if l==3 else 0) for p,q,z in rays)
    return f/8

def contact():
    for p in PROFILES:
        rows=data(*p)
        if p in (PROFILES[0], PROFILES[1], PROFILES[3]):
            x=Q(4899,1000)
            y=x if p!=PROFILES[3] else x/2
            assert lower(rows,x,y,0,1,())>Q(1,1000)
        else:
            lo,hi=Q(1224,10000),Q(1,7)
            assert bound(rows, (), [()], Q(3,2),Q(3,4),1)>lo+Q(1,50000)
            x,y,t,u,*rates=(Q(v,1000) for v in (33806,16648,8034,5139,1526,584,433,913,1541,951,1227))
            v=lower(rows,x,y,t,u,rates)
            assert v>max(upper_energy(z)+t*z for z in (lo,hi))+Q(1,1000)


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 2048 131072 43008 0",
    "Matched 12824 1620 8724",
    "Left 13494 144 75 59",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    contact()
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"joint", path/"joint.bin", path/"joint.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*13494
    flags = mask.read_bytes()
    assert len(flags) == 13494 and flags.count(64) == 3150
    return folder, dst, mask


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    import octmultisevenrows
    import octmultiflat
    import octmultihalfrow
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultisevenrows.records(), records(),
                  octmultiflat.records(), octmultihalfrow.records()
                  ) == (146456, 1785, 279, 185)
    print("Conductor 120. Joint local moments leave 13494 lifts.")


if __name__ == "__main__":
    run()
