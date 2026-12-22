"""Joint coordinate tests for the last quarter masses at conductor eight."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import os
from subprocess import PIPE, run as execute

import octmultisevenshift
import octmultisplit
from octmultifivepairbound import ROOT, COND, MODE, lower_root, lists

def lower(z, k, u):
    loss, r, v, x, y = z[7:12]
    assert not loss and z[3:7] in (
        (Q(1, 4), Q(1, 2), 0, Q(1, 4)),
        (Q(1, 4), Q(1, 2), 0, Q(3, 4)))
    pro = [(1+v)/2]
    for i in (12, 13, 3, 5, 4, 6):
        pro.extend([1-z[i], z[i]])
    pro.extend([y, v, x, r])
    total = 1+u
    for i, w, rays in lists(pro):
        d = COND[i]
        assert w >= 0
        b = min((MODE[i] not in (3, k))*p+u*q for p, q, _ in rays)
        total += w*b*(lower_root(d)+int(b < 0)*Q(1, ROOT))/d
    return total-Q(1, 10**8)


def proofs(table, data):
    checked = set()
    for i in range(0, len(data), 14):
        row = table[data[i]+256*data[i+1]-1]
        z = tuple(Q(v, 65536) for v in row[3:20])
        if any(z[:3]) or z[3] != Q(1, 4) or z[4] != Q(1, 2):
            continue
        if z not in checked:
            for k, a, d in ((5, 1-z[13], 60), (6, 1-z[5], 40)):
                val = max(lower(z, k, u) for u in (0, 1))
                assert val > lower_root(2*a/d)+Q(1, ROOT)
            checked.add(z)
    return len(checked)


SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Joint 6978 541056 1536",
    "Coordinate test 340984 35928",
    "Lifts 246 excluded 246 leaves 8074",
]


def verify(prefix, source, dest):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"octmultisevenbits"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        result = execute([str(exe), str(prefix), str(source), str(dest)],
                         cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert result.stdout.splitlines() == COUNTS, result.stdout
    table = [tuple(map(int, line.split())) for line in prefix.read_text().splitlines()]
    assert proofs(table, source.read_bytes()) == 3
    data = dest.read_bytes()
    assert len(data) == 8074*14
    ids = {data[j]+256*data[j+1]-1 for j in range(0, len(data), 14)}
    assert len(ids) == 67 and all(0 <= i < len(table) for i in ids)
    assert len({table[i][0] for i in ids}) == 38
    assert len({table[i][20:] for i in ids}) == 36


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    out = Path(folder.name)/"bits7.bin"
    verify(octmultisplit.projection(), octmultisevenshift.records(), out)
    return folder, out


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultifourjoint
    import octmultipairbalanced
    assert totals(octmultisplit.projection(), records(),
                  octmultifourjoint.records(), octmultipairbalanced.records()) == (31132, 402, 168, 96)
    print("Conductor 120. Joint coordinates exclude 246 signed lifts at valuation seven.")


if __name__ == "__main__":
    run()
