"""Last common supports at valuation seven."""
import os
from fractions import Fraction as Q
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultimatchmix as prior
import octmultisplit
from octmultifivepairbound import SCALE, EPS, sign, lists, bound, upper_energy
from octmultieightangle import divided
from octmultimirrorbound import profile
from octmultimatchangle import by_level, rays


SOURCE = Path(__file__).with_suffix(".cc").resolve()
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Last pair 34 232 18042 1504550 766764",
]

# Keys are (32 b_60, 32 r, 32 v). Witnesses have scale 10^7.
DATA = {
    (0, -14, 28): (15000000, 15000000, 1132590, 210734926, 319220367, 106807713, 205630221, 3899310, 13353230, 5374925, 8144538, 9265143, 21648588, 11396348, 1240993477, -923619),
    (0, -14, 32): (15000000, 15000000, 1132590, 210734926, 319220367, 106807713, 205630221, 3899310, 13353230, 5374925, 8144538, 9265143, 21648588, 11396348, 1240993477, -923619),
    (8, -10, 28): (15000000, 7500000, 1113883, 5118445002, 4879794338, 111807970, 10000000000, 5200864, 12569755, 6648230, 8565385, 8003479, 21648588, 10369689, 50396671890, -510630),
    (16, -10, 32): (15000000, 7500000, 1102237, 315000640, 58646663, 114860926, 378366458, 6096587, 12065385, 7758588, 8872836, 7053963, 21648588, 9874156, 2853911129, -613531),
}


def certify(key, row):
    j, r0, v0 = key
    values = (128+4*v0, 256, 0, 256-8*j, 8*j, 128, 128, 256, 0,
              128, 128, 256, 0, -128, 8*v0, 0, 8*r0)
    pro = tuple(Q(t, 256) for t in values)
    assert len(row) == 16 and all(abs(t) <= 10**6*SCALE for t in row)
    x0, y0, lo, x, y, h, u, *other = (Q(t, SCALE) for t in row)
    r, (v, a) = other[:7], other[7:]
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(list(lists(pro)), (), [()], x0, y0, 1) > lo+EPS
    assert v > 0 and u >= 0
    L = x+y+h+sum(2*t-t*t for t in r)-u*u/(4*v)
    for l, d, m, lev in by_level(pro):
        assert m >= 0
        if not m:
            continue
        A = x-sum(sign(l, g)*t*t for g, t in enumerate(r, 1))
        if l in (2, 3):
            A -= u/2
        B = y+2*sum(sign(l, g)*t for g, t in enumerate(r, 1))
        w = v if l == 5 else 0
        options = []
        for p, t, z, _, _ in rays(l, d, tuple(lev)):
            f = divided((A+2*w*a)*p+B*t+h*z, d)
            options.append(f-w*(a*a+Q(p*p, d)))
        L += m*min(options)
    assert L/8 > max(upper_energy(z)+h*z for z in (lo, Q(1, 7)))+EPS
    return values


def check(prefix, data, tags):
    if not __debug__:
        raise SystemExit("Assertions are required")
    keys = {certify(k, v) for k, v in DATA.items()}
    cat = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    assert len(cat) == 15159
    src, mask = data.read_bytes(), tags.read_bytes()
    assert len(src) == 14*100554 and len(mask) == 4*100554
    seen = set()
    n = 0
    for j in range(100554):
        p = src[14*j]+256*src[14*j+1]
        assert 1 <= p <= len(cat)
        s = int.from_bytes(mask[4*j:4*j+4], "little")
        assert s
        if cat[p-1][7]:
            assert s == 1 << 7 and prior.TAGS[7] == (3, 3, 13, 13, -1, 0)
            seen.add(profile(cat[p-1]))
            n += 1
        else:
            assert (s | (15 << 16)) == 15 << 16
    assert seen == keys and n == 5558


def run():
    src = prior.records()
    prefix = octmultisplit.projection()
    check(prefix, src, prior.tags())
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "matchend"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(src)], cwd=SOURCE.parent,
                    stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    import octmultithreefinish
    import octmultipairtags
    import octmultiscalar
    from octmultibranches import totals
    assert totals(prefix, octmultithreefinish.records(), octmultipairtags.records(),
                  octmultiscalar.records()) == (407973, 3378, 583, 445)
    print("Conductor 120. Excluded the matched pairs at valuation seven.")


if __name__ == "__main__":
    run()
