"""The common support case with four primitive modes at conductor 120."""
import os
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultifourgroups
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
    "Contact 52 2448 2 12 128 2432",
]
SPECIAL = (256, 256, 0, 256, 0, 128, 128, 192, 64, 128, 128, 192, 64,
           -128, 256, 0, -48)
BASE = (150000000, 75000000, 11400010, 3148284533, 1266712245, 1047922441,
        43564837, 168657906, 67326119, 90096886, 86073216, 166954548, 107754891)
SIGNS = ((0, 1, 1, 747711623), (1, 1, 1, 729025762),
         (1, 1, -1, 219661362), (1, -1, 1, 238347224))
GRAM = ((5, -49929208, -393375313, 0, 72181310),
        (2, 1446895, -43060351, -96949915, 1446895, 42303639,
         -47186280, -121031970, 20606916),
        (2, 40998122, -29317206, -99148107, 53926653, -27825498,
         -56984674, 19458098, 32146487),
        (4, -116187414, -592860753, 126119265, 45713462),
        (5, -124253990, -1088509847, 68691305, 82965799))


def values(raw):
    return [Q(a, SCALE) for a in raw]


def preliminary(key, coeff):
    pro = tuple(Q(i, 256) for i in key)
    data = list(lists(pro))
    x, y, lo, *args = values(coeff)
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(data, (), (), x, y, 1) > lo + EPS
    goal = max(upper_energy(t)+args[2]*t for t in (lo, Q(1, 7))) + EPS
    return pro, data, args, goal


def simple(m, key, coeff):
    pro, data, args, goal = preliminary(key, coeff)
    x, y, t, u = args[:4]
    assert m in (0, 1) and len(args) == 15-2*m and u >= 0
    chosen = (5,) if m else (4, 5)
    weights = {MODE.index(k): tuple(args[11+2*i:13+2*i]) for i, k in enumerate(chosen)}
    assert all(a > 0 for a, _ in weights.values())
    target = (2,) if m else (2, 4)
    assert bound(data, target, [tuple(weights)], x, y, t, u, args[4:11], weights) > goal


def special():
    pro, data, args, goal = preliminary(SPECIAL, BASE)
    x, y, t, *r = args
    low = x+y+t+sum(2*a-a*a for a in r)
    # Residual coefficients of D_2, D_3 and D_{i,s} in signature order.
    delta = [Q(0)]*6
    costs = [Q(0)]*8
    for s, a, b, v in SIGNS:
        assert s in (0, 1) and abs(a) == abs(b) == 1 and v >= 0
        q = Q(v, SCALE)
        costs[2] += a*q
        costs[3] += b*q
        delta[0] -= a*(1-2*s)*q
        delta[1] -= b*(1-2*s)*q
        delta[2+3*s] -= 2*q
        delta[4-s] -= 2*a*b*q
    for i, *w in GRAM:
        if i == 2:
            a, b, c, d, e, f, u, v = values(w)
            delta[0] -= 2*v*u
            low -= v*v
        else:
            assert i in (4, 5)
            a, u, v, w0 = values(w)
            delta[2*(i-3)] -= 2*u*v
            delta[2*(i-3)+1] -= 2*u*w0
            low -= (v*v+w0*w0)/2
    low -= sum(map(abs, delta))
    for i, d, mass, level in by_level(pro):
        assert mass >= 0
        A = x-sum(g*g*sign(i, j) for j, g in enumerate(r, 1))-costs[i]
        B = y+sum(2*g*sign(i, j) for j, g in enumerate(r, 1))
        three = ((1, 1), (Q(-1, 3), 1), (0, Q(-1, 2))) if d % 3 else (
            (1, 0), (-1, 0), (0, Q(3, 2)), (0, Q(-3, 2)))
        five = (1, -1) if d % 5 == 0 else (1, Q(-1, 5))
        terms = []
        for (x0, y0, h), (j, k), s, w in product(level, three, five, (1, Q(-1, 7))):
            p = x0*j*s*w
            q = (-1 if d == 5 else 2*sign(i, 5))*y0*j*s*w
            z = (-1 if d in (5, 8) else 1)*x0*k*s*w
            rational, radical = Q(0), A*p+B*q+t*z
            for l, *coeff in GRAM:
                if i != l:
                    continue
                if i == 2:
                    a, b, c, d0, e, f, u, v = values(coeff)
                    J = c*j+d0*k+e*s
                    L = a+b*h+J+f*x0
                    rational += 2*v*h*J
                else:
                    L, u, v, w0 = values(coeff)
                rational -= L*L+u*u*p*p/d
                radical -= 2*L*u*p
            terms.append(rational+divided(radical, d))
        low += mass*min(terms)
    assert low/8 > goal, (low/8, goal)


def reduce(prefix, src, mask, dst, flags):
    proved = {(SPECIAL, 0)}
    special()
    for line in SOURCE.with_suffix(".txt").read_text().splitlines():
        m, *a = map(int, line.split())
        key = tuple(a[:17])
        simple(m, key, a[17:])
        proved.add((key, m))
    assert len(proved) == 12
    table = [tuple(map(int, row.split())) for row in prefix.read_text().splitlines()]
    data, marks = src.read_bytes(), mask.read_bytes()
    assert len(data) == 14*len(marks) == 14*11648
    keep, left, pro = bytearray(), bytearray(), set()
    count = 0
    for j, flag in enumerate(marks):
        rec = data[14*j:14*j+14]
        i = int.from_bytes(rec[:2], "little")-1
        assert 0 <= i < len(table)
        if flag == 4:
            key = profile(table[i])
            assert all((key, m) in proved for m in (0, 1))
            count += key == SPECIAL
        else:
            assert flag == 32
            pro.add(i)
            keep.extend(rec)
            left.append(flag)
    assert count == 52
    assert len(keep) == len(left)*14 == 10940*14
    dst.write_bytes(keep)
    flags.write_bytes(left)
    assert len(pro) == 233
    assert len({table[i][0] for i in pro}) == 100
    assert len({table[i][20:] for i in pro}) == 31


def verify(prefix, base, src, mask, dst, flags):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultifourfinish"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(base), str(src), str(mask)], cwd=SOURCE.parent,
                    stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    reduce(prefix, src, mask, dst, flags)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    records = Path(folder.name)/"fourfinish.bin"
    bits = Path(folder.name)/"fourfinish.mask"
    verify(octmultisplit.projection(), octmultitwins.records(),
           octmultifourgroups.records(), octmultifourgroups.flags(), records, bits)
    return folder, records, bits


def records(j=0):
    assert j == 0
    return _data()[1]


def flags():
    return _data()[2]


@lru_cache(maxsize=1)
def combined():
    from octmultifourmesh import halves, quarters
    prefix = halves(records(), flags())
    assert len(prefix) == 0*14
    out = Path(_data()[0].name)/"combined.bin"
    out.write_bytes(prefix + quarters().read_bytes())
    return out


def run():
    from octmultibranches import totals
    import octmultisevenbits
    import octmultipairtransport
    assert totals(octmultisplit.projection(), octmultisevenbits.records(),
                  combined(), octmultipairtransport.records()) == (24432, 217, 83, 79)
    print("Conductor 120. Four primitive modes with two half masses are excluded.")


if __name__ == "__main__":
    run()
