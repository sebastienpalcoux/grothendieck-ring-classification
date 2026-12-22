"""Check the uniform dyadic bound at valuation 13/2 and conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
from functools import lru_cache


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Local orders 7418',
        'Odd projections 5404',
        'Height 5 projections 946366 126246 10625 2647129 7200 997 2875 207 2016 orders 2',
        'Character tests 0 0 0 0 864 0 0 0 1152 0 0 0',
        'Height 6 projections 946366 126246 10625 2662473 7214 31016 383443 204515 2976 orders 20',
        'Character tests 0 0 0 1040 1896 0 0 0 0 0 0 40',
    ]


@lru_cache(maxsize=1)
def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    source = Path(__file__).resolve().with_suffix(".cc")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultihigh"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(source), "-o", str(exe)], check=True)
        result = execute([str(exe)], cwd=source.parent, text=True,
                         stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print("Conductor 120, valuation 13/2. The dyadic twist order divides sixteen.")


if __name__ == "__main__":
    run()
