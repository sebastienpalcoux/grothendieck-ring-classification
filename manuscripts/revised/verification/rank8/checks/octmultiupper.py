"""Check the uniform dyadic bound at valuation seven and conductor 120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
from functools import lru_cache


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Height 5 936 104005 22029 776101 208272 20960 68',
        'Height 6 1008 668001 17714 183629 9216 624 18',
        'Unit trace 64 7/12288 3/36864 11/1265664 241/640000 31/166144 5/173632 29/2050624 41/6690368 13/11758272 71/2384768 3361/256 19/256',
        'Moment lattices 18 rejected 7 lifts 7968',
        'Supports 565, signatures 232',
        'No high dyadic levels at q=32, j=0',
    ]


@lru_cache(maxsize=1)
def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    import io
    from contextlib import redirect_stdout
    import octmultiupperbound
    bounds = io.StringIO()
    with redirect_stdout(bounds):
        octmultiupperbound.verify()
    assert bounds.getvalue().splitlines() == [
        'Profile 9 angular patterns 1309',
        'Profile 11 angular patterns 19',
        'Supports 565 rational certificates 136',
    ]
    source = Path(__file__).resolve().with_suffix(".cc")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultiupper"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(source), "-o", str(exe)], check=True)
        result = execute([str(exe)], cwd=source.parent, text=True,
                         stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print("Conductor 120, valuation seven. The dyadic twist order divides sixteen.")


if __name__ == "__main__":
    run()
