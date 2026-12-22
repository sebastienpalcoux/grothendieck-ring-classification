"""Signature bounds for two disjoint half-mass columns at conductor 120."""
import os
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultifourjoint
import octmultisplit
import octmultitwins
from octmultieightangle import divided
from octmultifivepairbound import MODE, EPS, bound, lists, sign, upper_energy
from octmultimatchangle import by_level
from octmultimirrorbound import profile

SOURCE = Path(__file__).resolve().with_suffix(".cc")
SCALE = 10**8
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Branch 3 45 55",
    "Branch 3 45 55",
    "Branch 6 16 56",
    "Branch 6 16 56",
    "Checked 3 4 240 720",
]
PRO = {3: (240, 256, 0, 192, 64, 128, 128, 192, 64, 128, 128, 192, 64, -128, 224, 0, -16),
       6: (256, 256, 0, 256, 0, 128, 128, 128, 128, 192, 64, 64, 192, -128, 256, 0, -16)}
COMMON = {(3, 5, 5): (300000000, 0, 12045300, 173177907380, 170965335750, 863001425,
                      100000000000, 56529153, 167675306, 79937461, 90010575, 74805975,
                      166954548, 95566666, 894427191000, -9682458),
          (6, 1, 6): (300000000, 0, 12143540, 2800683438, 539125556, 833178990,
                      82745862, 40268504, 196991524, 80625569, 127246993, 71997594,
                      115635142, 115823634, 3935016482, -28848354, 370050744, -7905694),
          (6, 5, 6): (300000000, 0, 12143540, 2800578937, 539090930, 833178990,
                      212384863, 40270039, 196997590, 80632216, 127297219, 71973383,
                      115671496, 115784804, 10100895795, -12888523, 949813984, -7905694)}
DIFFERENCE = (300000000, 0, 12045300, 3421497719, 1492668367, 863001425, 56529153,
              170096621, 80215783, 89487809, 74634866, 166954548, 95566666,
              435554230, 771230153, 30519919, 78837512, -13171329, -166992110,
              67854099, 2264648, -125691037, 61598913, -31963390, -45327541,
              -138376616, 25364999, 59736846, -149366721)


def begin(l, values):
    pro = tuple(Q(a, 256) for a in PRO[l])
    x, y, lo, *args = (Q(v, SCALE) for v in values)
    assert Q(94, 1000) <= lo < Q(1, 7)
    data = list(lists(pro))
    assert bound(data, (), (), x, y, 1) > lo + EPS
    target = max(upper_energy(t) + args[2]*t for t in (lo, Q(1, 7))) + EPS
    return pro, args, data, target


def common():
    assert set(COMMON) == {(3, 5, 5), (6, 1, 6), (6, 5, 6)}
    for (l, a, b), values in COMMON.items():
        _, args, data, target = begin(l, values)
        x, y, h, u = args[:4]
        weights = {MODE.index(k): tuple(args[11+2*i:13+2*i])
                   for i, k in enumerate(sorted({a, b}))}
        assert u >= 0 and all(q > 0 for q, _ in weights.values())
        low = bound(data, (2,), [tuple(weights)], x, y, h, u, args[4:11], weights)
        if a != b:
            low += sum(u*u/(64*q) for q, _ in weights.values())
        assert low > target


def difference():
    pro, args, data, target = begin(3, DIFFERENCE)
    x, y, t, *r = args[:10]
    u, v = args[10:12]
    w2, a2, b2, c2, d2, e2, extra = args[12:19]
    w4, a4, c4, d4, e4 = args[19:24]
    w5, a5 = args[24:]
    assert min(u, v) >= 0 and min(w2, w4, w5) > 0
    val = x+y+t+sum(2*q-q*q for q in r)-w2-(w4+w5)/2
    for l, d, mass, level in by_level(pro):
        assert mass >= 0
        a = x-sum(q*q*sign(l, g) for g, q in enumerate(r, 1))-(u+v if l == 2 else 0)
        b = y+sum(2*q*sign(l, g) for g, q in enumerate(r, 1))
        terms = []
        three = ((1, 1), (Q(-1, 3), 1), (0, Q(-1, 2))) if d % 3 else (
            (1, 0), (-1, 0), (0, Q(3, 2)), (0, Q(-3, 2)))
        five = (1, -1) if d % 5 == 0 else (1, Q(-1, 5))
        for (x0, y0, h), (j, k), s, w in product(level, three, five, (1, Q(-1, 7))):
            p = x0*j*s*w
            q = (-1 if d == 5 else 2*sign(l, 5))*y0*j*s*w
            z = (-1 if d in (5, 8) else 1)*x0*k*s*w
            f = a*p+b*q+t*z
            g = 0
            if l in (2, 4, 5):
                if l == 2:
                    J = c2*j+d2*k+e2*s
                    L, weight, r0 = a2+b2*h+J+extra*x0, w2, u-v
                    g = h*J
                elif l == 4:
                    L, weight, r0 = a4+c4*j+d4*k+e4*s, w4, 2*u
                else:
                    L, weight, r0 = a5, w5, 2*v
                g -= (r0*r0*p*p/d+L*L)/(4*weight)
                f += r0*p*L/(2*weight)
            terms.append(divided(f, d)+g)
        val += mass*min(terms)
    assert val/8 > target, (val/8, target)


def reduce(prefix, src, mask, dst, flags):
    common()
    difference()
    table = [tuple(map(int, row.split())) for row in prefix.read_text().splitlines()]
    data, marks = src.read_bytes(), mask.read_bytes()
    assert len(data) == 14*len(marks) == 14*13724
    keep, left, pro = bytearray(), bytearray(), set()
    counts = {3: 0, 6: 0}
    for j, flag in enumerate(marks):
        rec = data[14*j:14*j+14]
        i = int.from_bytes(rec[:2], "little")-1
        assert 0 <= i < len(table)
        if flag & 16:
            p = profile(table[i])
            l = 3 if p[10] == 128 else 6
            assert p == PRO[l]
            counts[l] += 1
            flag -= 16
        if flag:
            pro.add(i)
            keep.extend(rec)
            left.append(flag)
    assert counts == {3: 240, 6: 72}
    assert len(keep) == len(left)*14 == 13484*14
    assert len(pro) == 260
    assert len({table[i][0] for i in pro}) == 112
    assert len({table[i][20:] for i in pro}) == 41
    dst.write_bytes(keep)
    flags.write_bytes(left)


def verify(prefix, base, src, mask, dst, flags):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultifouravoid"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(base), str(src), str(mask)], cwd=SOURCE.parent,
                    stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    reduce(prefix, src, mask, dst, flags)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    records = Path(folder.name)/"fouravoid.bin"
    bits = Path(folder.name)/"fouravoid.mask"
    verify(octmultisplit.projection(), octmultitwins.records(),
           octmultifourjoint.records(), octmultifourjoint.flags(), records, bits)
    return folder, records, bits


def records(j=0):
    assert j == 0
    return _data()[1]


def flags():
    return _data()[2]


def run():
    from octmultibranches import totals
    import octmultisevenbits
    import octmultipairtransport
    assert totals(octmultisplit.projection(), octmultisevenbits.records(),
                  records(), octmultipairtransport.records()) == (29872, 392, 164, 94)
    print("Conductor 120. The disjoint groups test leaves 13484 four-mode lifts.")


if __name__ == "__main__":
    run()
