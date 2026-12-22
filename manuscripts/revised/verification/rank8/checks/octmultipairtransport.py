"""Transport of primitive phases on the pair (2,7), at v2(D)=7."""
from fractions import Fraction as Q
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairbalanced as prior
from octmultipairjoint import PROFILES
import octmultisplit
from octmultifivepairbound import COND, MODE, bound, lists, sign, upper_energy
from octmultieightangle import divided

SOURCE = Path(__file__).resolve().with_suffix(".cc")


def lower(rows, x, y, t, k, l, rates):
    f = x+y+t+sum(2*v-v*v for v in rates)
    for i, w, rays in rows:
        d = MODE[i]
        a = x-sum(v*v*sign(d, g) for g, v in enumerate(rates, 1))
        b = y+2*sum(v*sign(d, g) for g, v in enumerate(rates, 1))
        c = k if d == 2 else l if d == 7 else 0
        f += w*min(divided(a*p+b*q+t*z, COND[i])-c*q for p, q, z in rays)
    return f/8


def bounds():
    src = iter(SOURCE.with_suffix(".txt").read_text().splitlines())
    eps = Q(1, 10**7)

    def row(scale):
        return [Q(int(v), scale) for v in next(src).split()]

    for i, p in enumerate(PROFILES[:3], 1):
        a, b, r, v = p
        u = tuple(j for x in (a, b, 16, 0, 0, 16) for j in (32-x, x))
        rows = list(lists(tuple(Q(x, 32) for x in ((32+v)//2, *u, 0, v, 0, r))))
        n, start, a, b = row(10**6)
        assert n*10**6 == i and Q(1, 10) < start < Q(1, 7)
        assert bound(rows, (), [()], a, b, 1) > start + eps
        for j, target in enumerate((8499, [7400, 7890, 8500][i-1])):
            v, count = map(int, next(src).split())
            assert v == target and count > 0
            lo = start
            for _ in range(count):
                hi, x, y, t, k, l, *r = row(10**6)
                if not hi:
                    hi = Q(1, 7)
                assert lo < hi <= Q(1, 7) and len(r) == 7
                m = (k, l)[j]
                assert m >= 0 and (1291*k-5000*l, k)[j] == 0
                lhs = lower(rows, x, y, t, k, l, r) - m*Q(v, 80000)
                assert lhs > max(upper_energy(z)+t*z for z in (lo, hi)) + eps
                lo = hi
            assert lo == Q(1, 7)
    assert next(src, None) is None


COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Profile 8 16 60 48",
    "Profile 8 24 414 0",
    "Profile 16 0 1020 0",
    "Retained 8314 65 36 32",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    bounds()
    sources = (octmultisplit.projection(), prior.records(), prior.supports(), prior.cases())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"transport", path/"transport.bin", path/"transport.mask"
    kind = path/"transport.kind"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask), str(kind)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*8314
    flags = mask.read_bytes()
    assert len(flags) == 8314 and flags.count(64) == 966
    raw = kind.read_bytes()
    assert len(raw) == 8314
    assert [raw.count(k) for k in range(8)] == [2586, 0, 1552, 0, 3456, 0, 624, 96]
    return folder, dst, mask, kind


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def cases(j=0):
    assert j == 0
    return _data()[3]


def run():
    from octmultibranches import totals
    import octmultisevenbits
    import octmultifourjoint
    assert totals(octmultisplit.projection(), octmultisevenbits.records(),
                  octmultifourjoint.records(), records()) == (30112, 394, 164, 94)
    print("Conductor 120. Transport of the primitive phases leaves 8314 lifts.")


if __name__ == "__main__":
    run()
