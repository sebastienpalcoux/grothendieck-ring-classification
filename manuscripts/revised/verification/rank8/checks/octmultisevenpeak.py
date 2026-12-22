"""Primitive phase defects for the quarter masses of conductors eight and 120."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import os
from subprocess import PIPE, run as execute

import octmultisevenbits
import octmultisplit
from octmultifivepairbound import ROOT, COND, lower_root, lists

def lower(z, k):
    loss, r, v, x, y = z[7:12]
    assert not loss and not z[5]
    pro = [(1+v)/2]
    for i in (12, 13, 3, 5, 4, 6):
        pro.extend([1-z[i], z[i]])
    pro.extend([y, v, x, r])
    total = 2
    for i, w, rays in lists(pro):
        d = COND[i]
        assert w >= 0
        b = min(p+(d != k)*q for p, q, _ in rays)
        total += w*b*(lower_root(d)+int(b < 0)*Q(1, ROOT))/d
    assert total > 0
    return total*lower_root(k)-Q(1, 10**8)


def proofs(table, data):
    checked = set()
    for i in range(0, len(data), 14):
        row = table[data[i]+256*data[i+1]-1]
        z = tuple(Q(v, 65536) for v in row[3:20])
        if any(z[:3]) or z[3] != Q(3, 4) or z[4] or z[5] or z[8] != -Q(1, 16):
            continue
        if z not in checked:
            assert lower(z, 8) > Q(1305, 1000)
            assert lower(z, 120) > 2*z[6]-Q(11, 100)
            checked.add(z)
    return len(checked)


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Pairs 1460 systems 1356 matches 10200770 visits 23241376",
    "Removed 384 192 72 remain 7426",
]


def verify(prefix, source, dest):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultisevenpeak"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        result = execute([str(exe), str(prefix), str(source), str(dest)],
                         cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert result.stdout.splitlines() == COUNTS, result.stdout
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    assert proofs(table, source.read_bytes()) == 2
    data = dest.read_bytes()
    assert len(data) == 7426*14
    ids = {data[j]+256*data[j+1]-1 for j in range(0, len(data), 14)}
    assert len(ids) == 61 and all(0 <= i < len(table) for i in ids)
    assert len({table[i][0] for i in ids}) == 37
    assert len({table[i][20:] for i in ids}) == 35


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/"peak7.bin"
    verify(octmultisplit.projection(), octmultisevenbits.records(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultiquarterloss
    import octmultipairtransport
    assert totals(octmultisplit.projection(), records(),
                  octmultiquarterloss.records(), octmultipairtransport.records()) == (22536, 197, 83, 78)
    print("Conductor 120. Primitive phase defects and coordinate congruences exclude 648 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
