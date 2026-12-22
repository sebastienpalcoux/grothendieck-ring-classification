"""Primitive entries when the four active dyadic masses are odd quarters."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultifouravoid
import octmultifourjoint
import octmultisplit
from fractions import Fraction as Q
from octmultifivepairbound import lower_root, ROOT, MODE, COND, bound, lists, sign, upper_energy
from octmultimirrorbound import profile
from octmultifixedphase import deficit

ENERGY = {
    1: (30000000, 0, 1305598, 123402278, 44214689, 52890891, 10793966,
        8537488, 6400107, 8536989, 9346112, 13590230, 8979852, 13665736),
    3: (30000000, 0, 1327159, 99372673, 44528327, 44817042, 4201348,
        8657336, 8733236, 6666667, 14014899, 10020112, 10341260, 11945130),
}


def angular(p):
    m = p[12]//64
    assert m in (1, 3) and p[6] == p[8] == p[10] == 64
    if (p[16], p[14], p[4]) not in ((-112, 256, 0), (-112, 256, 64)) or (p[4] == 64 and m == 1):
        return min(deficit(p, u) for u in (0, 1))-Q(2, 3)-lower_root(Q(1, 12))
    data = list(lists(tuple(Q(t, 256) for t in p)))
    a, b, lo, x, y, t, u, *r = [Q(i, 10**7) for i in ENERGY[m]]
    assert bound(data, (), [()], a, b, 1) > lo + Q(1, 10**7)
    ans = x+y+t+sum(2*w-w*w for w in r)
    for i, mass, rays in data:
        h = MODE[i]
        j = x-sum(w*w*sign(h, g) for g, w in enumerate(r, 1))
        k = y+sum(2*w*sign(h, g) for g, w in enumerate(r, 1))
        def ray(l, v, n):
            d = COND[i]
            f = j*l+k*v+t*n
            end = f*(lower_root(d)+int(f<0)*Q(1, ROOT))/d
            if d % 8 == 0:
                end -= u*v*(lower_root(Q(8,d))+int(v>0)*Q(1, ROOT))
            return end
        ans += mass*min(ray(*z) for z in rays)
    cap = Q(1, 3)+sum(c/(2*lower_root(i)) for c, i in ((1,3),(1,5),(m,15)))
    return cap-(ans-8*max(upper_energy(z)+t*z for z in (lo, Q(1, 7)))-Q(1,10**7))/u


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Primitive types 2896 2220 2480 3152 192",
    "End 8044 85 28 22",
]


def halves(src, mask):
    data, marks = src.read_bytes(), mask.read_bytes()
    assert len(data) == 14*len(marks) and marks.count(32) == 10940
    assert all(0 < k <= 32 for k in marks)
    return b''.join(data[14*i:14*i+14] for i, b in enumerate(marks) if b < 32)


def proofs(prefix, src, mask):
    table = [tuple(map(int, row.split())) for row in prefix.read_text().splitlines()]
    data, marks = src.read_bytes(), mask.read_bytes()
    assert len(marks) == 13724 and len(data) == len(marks)*14
    profiles = {profile(table[int.from_bytes(data[14*i:14*i+2], "little")-1])
                for i, b in enumerate(marks) if b == 32}
    assert len(profiles) == 10
    for p in profiles:
        assert angular(p) < (Q(39, 1000) if p[12] == 64 else Q(69, 1000))


def verify(prefix, src, mask, dst, flags):
    if not __debug__:
        raise SystemExit("Assertions required")
    proofs(prefix, src, mask)
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"fourmesh"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(src), str(mask), str(dst), str(flags)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    assert flags.read_bytes() == bytes([32])*8044
    assert dst.stat().st_size == 14*8044


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    dst, mask, both = (Path(folder.name)/p for p in ("mesh.bin", "mesh.mask", "both.bin"))
    verify(octmultisplit.projection(), octmultifourjoint.records(),
           octmultifourjoint.flags(), dst, mask)
    half = halves(octmultifouravoid.records(), octmultifouravoid.flags())
    assert len(half) == 14*2544
    both.write_bytes(half + dst.read_bytes())
    return folder, dst, both


def quarters():
    return _data()[1]


def records(j=0):
    assert j == 0
    return _data()[2]


def run():
    from octmultibranches import totals
    import octmultisevenbits
    import octmultipairtransport
    assert totals(octmultisplit.projection(), octmultisevenbits.records(),
                  records(), octmultipairtransport.records()) == (26976, 244, 92, 85)
    print("Conductor 120. Four odd quarters leave 8044 lifts.")


if __name__ == "__main__":
    run()
