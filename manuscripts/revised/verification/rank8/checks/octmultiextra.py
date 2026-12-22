"""Positive mass at conductor sixty for v_2(D)=13/2."""
from fractions import Fraction as Q
from pathlib import Path
import os
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import octmultisparse
from functools import lru_cache
from octmultifivepairbound import MODE, COND, lists, sign, lower_root, ROOT, upper_energy

SCALE = 10**7
EPS = Q(1, SCALE)


def bound(row):
    split = row[0]
    profile = [Q(x,32) for x in row[1:18]]
    assert split in (0,4)
    assert max(map(abs, row)) <= SCALE*10**6
    # The same two lists at 12 and 60, now with some mass unavailable.
    first = {}
    for i in (0,1):
        a,b = profile[1+2*i:3+2*i]
        assert 0 < a <= a+b <= 1
        first[i] = a
        profile[1+2*i] = 1-b
    data = []
    for i, mass, rays in lists(profile):
        if i in first:
            mass = first.pop(i)
        assert mass >= 0
        data.append((i,mass,rays))
    assert not first

    def minimum(x,y,h,w,d0,d1,d2,r):
        if not split:
            assert not (d0 or d1 or d2)
        value = x + y + h + w*sum(2*t-t*t for t in r)
        for i, mass, rays in data:
            m, d = MODE[i], COND[i]
            px = x-w*sum(sign(m,g)*t*t for g,t in enumerate(r,1))
            py = y+2*w*sum(sign(m,g)*t for g,t in enumerate(r,1))
            trials = []
            for j, (p,q,z) in enumerate(rays):
                f = px*p+py*q+h*z
                v = f*(lower_root(d)+(Q(1,ROOT) if f < 0 else 0))/d
                if m == 4:
                    v += d0*(j//2 != 0)
                elif m in (2,6):
                    v += (1 if m == 2 else -1)*(d1,d2,0)[j//2]
                trials.append(v)
            value += mass*min(trials)
        return value

    x,y,d0,d1,d2,lo = [Q(k,SCALE) for k in row[18:24]]
    assert minimum(x,y,1,0,d0,d1,d2,()) > 8*lo+EPS
    n = row[24]
    assert n in (0,1) and len(row)==25+14*n
    if n == 0:
        assert lo > Q(1,7)
        return
    assert Q(94,1000) < lo < Q(1,7)
    hi,x,y,h,d0,d1,d2,*r = [Q(k,SCALE) for k in row[25:]]
    assert row[25]==round(Q(SCALE,7))
    v = minimum(x,y,h,1,d0,d1,d2,r)
    assert v > 8*max(upper_energy(z)+h*z for z in (lo,Q(1,7)))+EPS


def bounds():
    rows = Path(__file__).with_suffix(".txt").read_text().splitlines()
    assert len(rows)==22
    for row in rows:
        bound(list(map(int,row.split())))


SOURCE = Path(__file__).resolve().with_suffix(".cc")


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Signed 1357 52820 154942 135084 104068 103284 103284 103284 103284',
        'Lifts 1357 103284 873 180 648',
        'Codes 25092 3',
        'Codes 13104 3 163 165',
        'Codes 1400 163',
        'Codes 15576 163 165',
        'Codes 46600 165',
        'Codes 864 4428',
        'Left 77544 592 155 77',
    ], output


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    bounds()
    src = octmultisparse.records(2)
    folder = TemporaryDirectory()
    exe = Path(folder.name) / SOURCE.stem
    dst = Path(folder.name) / "signed.txt"
    execute([os.environ.get("CXX","c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    check(p.stdout)
    with dst.open() as data:
        assert sum(1 for line in data)==77544
    return folder, dst


def records():
    return _data()[1]


def run():
    records()
    print("Conductor 120. Positive mass at sixty leaves 77544 signed lifts on 592 projections.")


if __name__ == "__main__":
    run()
