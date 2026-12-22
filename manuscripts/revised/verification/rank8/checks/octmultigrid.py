"""Sign test at dyadic valuations 13/2 and 7 in the multiquadratic field."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / src.stem
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], cwd=src.parent, stdout=PIPE, check=True, text=True)
        assert result.stdout == "tuples 222360 linear 26641 extra 56 least 944\n"
    print("Conductor 120, precision 32. Both valuations have seven equal signs and z_0 > 0.0944.")


if __name__ == "__main__":
    run()
