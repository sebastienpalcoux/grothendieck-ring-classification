"""Coordinate parity at two on proper supports."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultibalance
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Coordinate 44 222 261",
    "Companion 3 0 132 36 1928 16370 13944 19056 3648 0",
    "Companion 6 0 16 4320 0 0 0 0 0 0",
    "Companion 7 792 68 46216 128 0 0 0 0 0",
    "Second 55866 335 31 51",
]


def verify(projections, records, output):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmulticoordtest"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(output)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "co.bin"
    verify(octmultisplit.projection(), octmultibalance.records(), output)
    assert output.stat().st_size == 14*55866
    assert len(Path(str(output)+".txt").read_text().splitlines()) == 261
    marks = Path(str(output)+".mask").read_bytes()
    assert len(marks) == 55866 and marks.count(16) == 792
    for line in Path(str(output)+".txt").read_text().splitlines():
        _, l, w, m, *r = map(int, line.split())
        if w == 8:
            continue
        n = r[10]
        codes = tuple(r[11:11+2*n])
        assert m == 2 and l == 3 and r[2] == 0 and r[7] == int(w == 4)
        if w == 4:
            assert codes == (4, 13, 13, 13) and r[4] == 4
        else:
            assert codes == (4, 13, 13, 4, 13, 13)
    return folder, output


def records(j=0):
    assert j == 0
    return _data()[1]


def groups():
    return Path(str(records())+".txt")


def supports():
    return Path(str(records())+".mask")


def run():
    import octmultithreegram
    import octmultipairtags
    import octmultimatchgram
    from octmultibranches import totals
    first, second = octmultimatchgram.records(), records()
    m, n = first.read_bytes(), second.read_bytes()
    a = {m[i:i+14] for i in range(0, len(m), 14)}
    assert sum(n[i:i+14] in a for i in range(0, len(n), 14)) == 24480
    assert totals(octmultisplit.projection(), octmultithreegram.records(),
                  octmultipairtags.records(), first, second) == (685307, 4485, 602, 477)
    print("Conductor 120. Checked coordinate parity on proper supports.")


if __name__ == "__main__":
    run()
