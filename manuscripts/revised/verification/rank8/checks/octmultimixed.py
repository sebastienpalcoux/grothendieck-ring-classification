"""Integral row tests with active modes at sixty and one hundred twenty."""
from pathlib import Path
from tempfile import TemporaryDirectory
from functools import lru_cache
import os
from subprocess import run as execute, PIPE
import octmultihalfjoint


SOURCE = Path(__file__).resolve().with_suffix(".cc")


def check(src, dst, output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Count 80 35704 14448 856 0 0',
        'Count 80 47200 0 0 0 0',
        'Count 28 2188 2188 336 336 24',
        'Input 2140 2',
        'Left 1520 36 14 14',
    ], output
    rows = src.read_text().splitlines()
    assert len(rows) == 2140
    rest = []
    for row in rows:
        data = list(map(int, row.split()))
        assert len(data) == 134
        u = data[1:69]
        if not u[26] and (not u[52] or
                (u[27] == u[46] == 32768 and not u[50])):
            rest.append(row)
    assert len(rest) == 1520
    assert dst.read_text().splitlines() == rest


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultihalfjoint.records()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / SOURCE.stem
    dst = Path(folder.name) / "signed.txt"
    execute([os.environ.get("CXX","c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    check(src, dst, p.stdout)
    with dst.open() as data:
        assert sum(1 for line in data)==1520
    return folder, dst


def records():
    return _data()[1]


def run():
    records()
    print("Conductor 120. Excluded three patterns with positive primitive masses at sixty and one hundred twenty.")


if __name__ == "__main__":
    run()
