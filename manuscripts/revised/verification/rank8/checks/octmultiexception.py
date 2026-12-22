"""Exceptional lists at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiscalar
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Separate 0 1032",
    "Separate 4 920",
    "Separate 19 896",
    "Orders 1 7 2",
]


def verify(projections, records, mask, output, marks):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultiexception"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(mask), str(output), str(marks)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "exception.bin"
    marks = Path(folder.name) / "exception.mask"
    verify(octmultisplit.projection(), octmultiscalar.records(),
           octmultiscalar.supports(), output, marks)
    assert output.stat().st_size == 14*1816
    assert marks.stat().st_size == 1816
    return folder, output, marks


def records(j=0):
    assert j == 0
    return _data()[1]


def supports():
    return _data()[2]


def partition(src, flags, test):
    a,b=src.read_bytes(),flags.read_bytes()
    assert len(a)==14*len(b)
    return b''.join(a[i*14:i*14+14] for i,k in enumerate(b) if test(k))


def separate(src, flags, case, marks, ordinary, special):
    core = partition(src,flags,lambda k:k==3)
    assert len(core)==14*16042
    extra = partition(case,marks,lambda k:k==19)
    seven = partition(case,marks,lambda k:k==4)
    assert len(extra)==14*896 and len(seven)==14*920
    assert case.stat().st_size==len(extra)+len(seven)
    exc = partition(src,flags,lambda k:k==16)
    old = {exc[i:i+14] for i in range(0,len(exc),14)}
    keep=case.read_bytes()
    assert all(keep[i:i+14] in old for i in range(0,len(keep),14))
    ordinary.write_bytes(core+extra)
    special.write_bytes(seven)


@lru_cache(maxsize=1)
def branches():
    folder, case, marks = _data()
    three = Path(folder.name) / "three.bin"
    seven = Path(folder.name) / "seven.bin"
    separate(octmultiscalar.records(), octmultiscalar.supports(), case,
             marks, three, seven)
    return three, seven


def run():
    import octmultithreefinish
    import octmultipairregular
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultithreefinish.records(),
                  octmultipairregular.records(), *branches()) == (372848, 3175, 518, 377)
    print("Conductor 120. Checked the exceptional lists with companion three.")


if __name__ == "__main__":
    run()
