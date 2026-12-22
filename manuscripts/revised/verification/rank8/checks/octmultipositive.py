"""Sign test at dyadic valuations 6, 13/2 and 7 in the multiquadratic field."""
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
        assert result.stdout == (
            'unit classes 32768 with odd projections 32768 reduction at eight 512\n'
            'q 16 unit subgroup 32768\n'
            'doubled moments 64 109\n'
            'orders 0 6484 6056 210 217 1\n'
            'q 16 unit subgroup 32768\n'
            'orders 2 7418 6645 207 566 0\n'
            'q 16 unit subgroup 32768\n'
            'orders 16 4434 118 432 53 vacuum 10 10 91 24\n'
        )
    print("Conductor 120, valuations 6, 13/2 and 7. The induction congruences and 109 center moments leave only positive signs.")


if __name__ == "__main__":
    run()
