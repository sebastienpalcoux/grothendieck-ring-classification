"""A linked pair of phases for a quarter mass at conductor eight."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import os
from subprocess import PIPE, run as execute

import octmultisevenlead
import octmultisplit
from octmultifivepairbound import ROOT, COND, lower_root, lists

def deficit(z, u):
    loss, r, v, x, y = z[7:12]
    assert not loss
    pro = [(1+v)/2]
    for i in (12, 13, 3, 5, 4, 6):
        pro.extend([1-z[i], z[i]])
    pro.extend([y, v, x, r])
    a = Q(1, 3)+2*z[4]/lower_root(3) - (1+u)*lower_root(8)
    for i, w, rays in lists(pro):
        d = COND[i]
        assert w >= 0
        t = min(u*p+(d not in (8, 24))*q for p, q, _ in rays)
        a -= w*t*(lower_root(Q(8, d))+int(t < 0)*Q(1, ROOT))
    return a+Q(1, 10**8)


def proofs(table, data):
    checked = set()
    for i in range(0, len(data), 14):
        row = table[data[i]+256*data[i+1]-1]
        z = tuple(Q(v, 65536) for v in row[3:20])
        if any(z[:3]) or z[3] != Q(1, 4) or z[5] or z[6]:
            continue
        if z[8] != Q(-5, 16) or data[i+10] != 32 or data[i+12] != 32:
            continue
        assert z[4] in (Q(1, 4), Q(3, 4))
        if z not in checked:
            assert min(deficit(z, u) for u in (0, 1)) < Q(37, 1000)
            checked.add(z)
    return len(checked)


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Restrictions 1016 from 15 lattices",
    "Coordinate test 267147 50244",
    "Lifts 6316 excluded 6070 leaves 8320",
    "Pattern 1 1 0 2 count 138",
    "Pattern 1 2 0 1 count 96",
    "Pattern 1 2 0 3 count 12",
]


def verify(prefix, source, dest):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultisevenshift"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        result = execute([str(exe), str(prefix), str(source), str(dest)],
                         cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert result.stdout.splitlines() == COUNTS, result.stdout
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    assert proofs(table, source.read_bytes()) == 4
    data = dest.read_bytes()
    assert len(data) == 8320*14
    ids = {data[j]+256*data[j+1]-1 for j in range(0, len(data), 14)}
    assert len(ids) == 74 and all(0 <= i < len(table) for i in ids)
    assert len({table[i][0] for i in ids}) == 38
    assert len({table[i][20:] for i in ids}) == 36


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/"shift7.bin"
    verify(octmultisplit.projection(), octmultisevenlead.records(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultifourpure
    import octmultipairbalanced
    assert totals(octmultisplit.projection(), records(), octmultifourpure.records(),
                  octmultipairbalanced.records()) == (32294, 427, 175, 99)
    print("Conductor 120. A shift at two and a coordinate at five exclude 6070 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
