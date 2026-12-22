"""Integral row equations for two quarter masses in conductor 120."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run as execute, PIPE
import os

import octmultihalfentry


def check(output):
    assert output.splitlines()==[
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Lifts 2908 240 4',
        'Rows 85800 864 216 1512'],output


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src=Path(__file__).resolve().with_suffix(".cc")
    with TemporaryDirectory() as folder:
        exe=Path(folder)/src.stem
        execute([os.environ.get("CXX","c++"),"-std=c++17","-O3",
                 str(src),"-o",str(exe)],check=True)
        p=execute([str(exe),str(octmultihalfentry.records())],
                  cwd=src.parent,stdout=PIPE,text=True,check=True)
        check(p.stdout)
    print("Conductor 120. Both quarter masses at eight and sixty exclude all 240 remaining signed lifts.")


if __name__=="__main__":
    run()
