"""Valuation seven. The smaller groups in the remaining three pairs."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairtags as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Further 3 5916 2664 0",
    "Further 9 35000 19418 0",
    "Small 7337 147296 152679 1081 357 177",
]


def verify(output, old_flags, records, flags):
    assert output.splitlines() == COUNTS, output
    assert records.stat().st_size == 14 * 152679
    kept = bytes(k & ~1 for k in old_flags.read_bytes() if k > 1)
    assert flags.read_bytes() == kept and len(kept) == 152679


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports(),
               prior.shapes(), prior.signatures())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"small", path/"small.bin", path/"small.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask)],
                cwd=SOURCE.parent, check=True, stdout=PIPE, text=True)
    verify(p.stdout, sources[2], dst, mask)
    return folder, dst, mask


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    records()
    import octmultithreefinish
    import octmultiscalar
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultithreefinish.records(), records(),
                  octmultiscalar.records()) == (379263, 3205, 528, 391)
    print("Conductor 120. Excluded the smaller groups in the further pairs.")


if __name__ == "__main__":
    run()
