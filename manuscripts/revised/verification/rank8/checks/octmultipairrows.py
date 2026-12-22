"""At valuation seven, second rotations on the remaining regular groups."""
import os
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairorbit
import octmultisplit
from octmultifivepairbound import (
    COND, MODE, ROOT, lists, lower_root, sign, upper_energy
)

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "Universal 128000 0 0 0 1024 0 0 2048 43008",
    "q 16 unit subgroup 32768",
    "Types 37251 75 128",
    "Steps 23739 13520 3864 10469 11072 3564 1625 4664 3492 1625 4664 3372",
    "Rows 7337 1662 510 286 245754",
]


def radical(f, d):
    """Lower bound for f divided by the square root of d."""
    return f * (lower_root(d) + (Q(1, ROOT) if f < 0 else 0)) / d


def lower(profile, x, y, t, c, rates=(0,)*7):
    value = x + y + t + sum(2*w-w*w for w in rates)
    for i, mass, rays in lists(profile):
        if not mass:
            continue
        d = COND[i]
        a = x - sum(w*w*sign(MODE[i], g) for g, w in enumerate(rates, 1))
        b = y + sum(2*w*sign(MODE[i], g) for g, w in enumerate(rates, 1))
        if d != 8:
            terms = [radical(a*p+b*q+t*z, d) for p, q, z in rays]
        else:
            # Order of the endpoints in octmultifivepairbound.lists.
            h = 1 if rays[0][0] else -1
            jvals = (1, 1, Q(-1, 3), Q(-1, 3), 0, 0)
            assert len(rays) == len(jvals)
            terms = [radical(a*p+b*q+t*z, d) + c*h*j
                     for j, (p, q, z) in zip(jvals, rays)]
        value += mass*min(terms)
    assert isinstance(value, Q)
    return value/8


def angular():
    rates = tuple(Q(k, 100) for k in (50, 132, 64, 88, 78, 200, 114))
    for a, b in ((-10, 24), (-14, 28), (-10, 28)):
        v, r = Q(b, 32), Q(a, 32)
        p = ((1+v)/2, 1, 0, Q(3, 4), Q(1, 4), Q(1, 2), Q(1, 2),
             1, 0, Q(1, 2), Q(1, 2), 1, 0, Q(-1, 2), v, 0, r)
        # The split into two signs at conductor 40 divides the mass by 2.
        p = tuple(map(Q, p))
        assert lower(p, Q(3, 2), Q(3, 4), 1, Q(-37, 100)) > Q(1261, 10000)
        assert lower(p, 14, Q(58, 5), Q(13, 2), Q(-14, 5), rates) > Q(199, 100)
    for z in (Q(126, 1000), Q(1, 7)):
        assert upper_energy(z) + Q(13, 2)*z < Q(194, 100)
    # For the other pair use the largest allowed mass at conductor five.
    for L, tminus in ((Q(3, 5), Q(23, 16)), (Q(4, 5), Q(22, 16))):
        w = (1, 1, Q(2, 3), 1, L, 1, Q(1, 2)+tminus/3)
        assert sum(a/lower_root(d) for a, d in zip(w, COND)) < Q(1495, 1000)


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    angular()
    src = octmultisplit.projection()
    signed = octmultipairorbit.records()
    flags = octmultipairorbit.supports()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultipairrows"
    dst = Path(folder.name) / "rows.bin"
    bits = Path(folder.name) / "rows.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(flags), str(dst), str(bits)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 245754
    assert bits.stat().st_size == 245754
    return folder, dst, bits


def records(j=0):
    assert not j
    return _data()[1]


def supports(j=0):
    assert not j
    return _data()[2]


def run():
    import octmultithreehalf
    import octmultimatchangle
    import octmultiadjoint
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultithreehalf.records(),
                  records(), octmultimatchangle.records(),
                  octmultiadjoint.records()) == (941387, 6339, 677, 613)
    print("Conductor 120. Checked second rotations on the regular groups.")


if __name__ == "__main__":
    run()
