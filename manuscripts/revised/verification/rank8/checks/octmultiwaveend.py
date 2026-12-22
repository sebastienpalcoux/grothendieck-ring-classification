"""The columns at conductors 8 and 40 exclude the remaining pair 24,120."""
from pathlib import Path
import os
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

import octmultiwaveblock
import octmultiwaveendbound


def check(output):
    assert output.splitlines() == [
        "unit classes 32768 with odd projections 32768 reduction at eight 512",
        "q 16 unit subgroup 32768",
        "Outer 822224 24 21 360 3 96 432",
        "Joint 15168 2880 3456",
        "Tests 102 8 14 0",
        "Tests 102 12 14 0",
        "Tests 204 6 17 17",
        "Tests 204 10 16 16",
        "Tests 254 2 12 0",
        "Tests 254 6 15 15",
        "Tests 254 8 15 0",
        "Tests 254 12 7 0",
    ], output


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    octmultiwaveendbound.verify()
    src = Path(__file__).resolve().with_suffix(".cc")
    records = octmultiwaveblock.records()
    with TemporaryDirectory() as d:
        exe = Path(d) / src.stem
        execute([os.environ.get("CXX","c++"),"-std=c++17","-O3",
                 str(src),"-o",str(exe)],check=True)
        result = execute([str(exe),str(records)],cwd=src.parent,
                         text=True,stdout=PIPE,check=True)
        check(result.stdout)
    print("Conductor 120. The two further columns exclude the pair 24,120 at valuation 13/2.")


if __name__=="__main__":
    run()
