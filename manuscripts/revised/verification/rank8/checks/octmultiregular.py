"""Exact certificates for the common support at q=32, j=2."""
from fractions import Fraction as Q
from pathlib import Path
from octmultifivepairbound import COND, MODE, lists, sign, ROOT, lower_root, upper_energy

SCALE = 10**7
EPS = Q(1, 10**7)


def check_row(row):
    tag, split, no3 = row[:3]
    profile = tuple(Q(v, 32) for v in row[3:20])
    data = list(lists(profile))
    i, j = [MODE[k] for k in (2, 4, 3, 5) if profile[2*k + 2]]
    assert 0 <= tag < 8 and split in (0, 2, 4, 6) and no3 in (0, 1)
    assert all(abs(x) <= 10**6*SCALE for x in row)

    def minimum(x, y, h, w, cross, d0, d1, d2, r, a, b, c, angular=True):
        if not no3:
            assert not cross
        if not split:
            assert not (d0 or d1 or d2)
        if not tag:
            assert not (a or b or c)
        cost = max(abs(b), abs(c)) if i ^ j == tag else abs(b) + abs(c)
        v = x + y + h + w*sum(2*t-t*t for t in r) - a*a - cost*cost
        ps, ys = [], []
        for l in MODE:
            ax = x - w*sum(sign(l, g)*t*t for g, t in enumerate(r, 1))
            ps.append(ax + 2*((l == tag)*a + (l == i)*b + (l == j)*c))
            ys.append(y + 2*w*sum(sign(l, g)*t for g, t in enumerate(r, 1)))
        level = 0
        for k, weight, rays in data:
            l, d = MODE[k], COND[k]
            assert weight >= 0
            g = lower_root(d)
            values = []
            for pos, (p, u, z) in enumerate(rays):
                f = ps[k]*p + ys[k]*u + h*z
                low = g + (Q(1, ROOT) if f < 0 else 0)
                t = (f*low - (angular and l == tag)*p*p)/d
                if l in (2, 4, 6):
                    end = pos//2
                    if l == 2:
                        t += cross*(1 if level < 2 else -1)*(1, Q(-1, 3), 0)[end]
                    if l == split:
                        t += d0*(end != 0)
                    else:
                        t += (1 if l < (l ^ split) else -1)*(d1, d2, 0)[end]
                values.append(t)
            v += weight*min(values)
            if l == 2:
                level += 1
        assert level == 4
        return v

    x, y, t, d0, d1, d2, lo = [Q(v, SCALE) for v in row[20:27]]
    n = row[27]
    assert n >= 0 and len(row) == 28 + 19*n
    assert minimum(x, y, 1, 0, t, d0, d1, d2, (0,)*7, 0, 0, 0, False) > 8*lo + EPS
    if not n:
        assert lo > Q(1, 7)
        return
    assert Q(94, 1000) < lo < Q(1, 7)
    for m in range(n):
        start = 28 + 19*m
        hi, x, y, h, w, t, d0, d1, d2, *r = [Q(v, SCALE) for v in row[start:start+19]]
        if m + 1 == n:
            hi = Q(1, 7)
        assert w >= 0 and lo < hi <= Q(1, 7)
        v = minimum(x, y, h, w, t, d0, d1, d2, r[:7], *r[7:])
        assert v > 8*max(w*upper_energy(z) + h*z for z in (lo, hi)) + EPS
        lo = hi



def certificates():
    rows = Path(__file__).with_suffix('.txt').read_text().splitlines()
    assert len(rows) == 440
    for row in rows:
        check_row(list(map(int, row.split())))


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'Tests 2019',
        'Pair 23 6129 1642774 0 173200 173200 111232 901 284432 203',
        'Pair 26 1414 723513 2736 12960 15696 17328 88 33024 47',
        'Pair 27 4439 1148890 81229 78039 115497 139456 756 254953 194',
        'Pair 36 11 1440 0 0 0 0 0 0 0',

    ], output


def verify():
    import os
    from subprocess import run as execute, PIPE
    from tempfile import TemporaryDirectory
    import octmultisparse
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    source = Path(__file__).resolve().with_suffix('.cc')
    path = octmultisparse.records(2)
    with TemporaryDirectory() as d:
        exe = Path(d)/source.stem
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(source), "-o", str(exe)], check=True)
        result = execute([str(exe), str(path)], cwd=source.parent,
                         text=True, stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print("Conductor 120. Checked 440 orbit bounds and the four pairs at order sixteen.")


if __name__ == '__main__':
    run()
