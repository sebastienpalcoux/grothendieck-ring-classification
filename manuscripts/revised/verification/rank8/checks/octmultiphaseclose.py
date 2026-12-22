"""Residues at five for the last disjoint profile."""
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiphasesplit
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "Contact 2 256 256 256",
]


def verify(catalog, src):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"phaseclose"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(catalog), str(src)], cwd=SOURCE.parent,
                    stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


def run():
    from octmultibranches import totals
    import octmultifourpure
    import octmultisevenlead
    import octmultipairbalanced
    cat = octmultisplit.projection()
    verify(cat, octmultiphasesplit.records())
    assert totals(cat, octmultisevenlead.records(), octmultifourpure.records(),
                  octmultipairbalanced.records()) == (38364, 542, 181, 101)
    print("Conductor 120. Isolation at five excludes the last 102 disjoint lifts.")


if __name__ == "__main__":
    run()
