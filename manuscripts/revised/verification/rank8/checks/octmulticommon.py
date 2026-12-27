"""Check the common support of two primitive modes at valuation 13/2 and conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
from functools import lru_cache


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Orders 7418 5404',
        'Pair 11020 10964 1708100 66770 6180657 1137975 1427948 683236 484488 1742 1466 276',
    ]


@lru_cache(maxsize=1)
def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    source = Path(__file__).resolve().with_suffix(".cc")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmulticommon"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(source), "-o", str(exe)], check=True)
        result = execute([str(exe)], cwd=source.parent, text=True,
                         stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print("Conductor 120, valuation 13/2. The two primitive half-masses have a common support of size eight.")


if __name__ == "__main__":
    run()
