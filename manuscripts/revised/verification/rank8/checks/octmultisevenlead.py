"""Leading coefficient of the conductor-eight mode at valuation seven."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import os
from subprocess import PIPE, run as execute

import octmultisevencontact
import octmultisplit
from octmultifivepairbound import EPS, SCALE, bound, lists, upper_energy


def angular(z):
    assert not any(z[:3]) and not z[7] and z[3] == 16
    z = tuple(Q(a, 32) for a in z)
    _, r, v, x, y = z[7:12]
    profile = [(1+v)/2]
    for i in (12, 13, 3, 5, 4, 6):
        profile.extend([1-z[i], z[i]])
    return list(lists(profile+[y, v, x, r]))


def check(row):
    assert len(row) == 33 and max(map(abs, row)) <= 10**6*SCALE
    z = row[:17]
    assert z[3:7] == (16, 8, 0, 24)
    data = angular(z)
    x0, y0, lo, x, y, h, u, *rest = (Q(t, SCALE) for t in row[17:])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(data, (), (), x0, y0, 1) > lo+EPS
    rates = rest[:7]
    lam, q = rest[7:]
    assert u > 0 and lam > 0
    val = bound(data, (2,), [(3,)], x, y, h, u, rates, {3: (lam, q)})
    assert val > max(upper_energy(t)+h*t for t in (lo, Q(1, 7)))+EPS
    return z


def proofs():
    data = angular((0, 0, 0, 16, 0, 8, 8, 0, -14, 32, 0, 0, 8, 8, 0, 0, 0))
    data = [(i, w, [(p, 0 if i == 2 else y, t) for p, y, t in rays])
            for i, w, rays in data]
    assert 8*bound(data, (), (), 0, 1, 0) > Q(219, 1000)+EPS
    return {check(tuple(map(int, line.split())))
            for line in Path(__file__).with_suffix('.txt').read_text().splitlines()}


SOURCE = Path(__file__).resolve().with_suffix(".cc")
CERT = SOURCE.with_suffix(".txt")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Lifts 18750 14390",
    "Matched 3516 excluded 3484 864 12",
]


def verify(prefix, source, dest):
    if not __debug__:
        raise SystemExit("Assertions are required")
    assert len(proofs()) == 3
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultisevenlead"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        result = execute([str(exe), str(prefix), str(source), str(CERT), str(dest)],
                         cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert result.stdout.splitlines() == COUNTS, result.stdout
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    data = dest.read_bytes()
    assert len(data) == 14390*14
    ids = {data[j]+256*data[j+1]-1 for j in range(0, len(data), 14)}
    assert len(ids) == 189 and all(0 <= i < len(table) for i in ids)
    assert len({table[i][0] for i in ids}) == 48
    assert len({table[i][20:] for i in ids}) == 43


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/"lead7.bin"
    verify(octmultisplit.projection(), octmultisevencontact.records(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    import octmultifourmodes
    from octmultibranches import totals
    import octmultipairpeak
    import octmultiphaseangle
    n = totals(octmultisplit.projection(), records(), octmultifourmodes.records(),
               octmultipairpeak.records(), octmultiphaseangle.records())
    assert n == (45038, 637, 194, 114)
    print("Conductor 120. A leading radical excludes 4360 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
