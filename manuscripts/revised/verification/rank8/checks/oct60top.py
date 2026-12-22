"""Exact dyadic level at conductor sixty."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import oct60energy


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'oct60top'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], input=oct60energy.inputs(),
                         stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines() == [
            '200 384000 384000',
            'Eighth roots 2880 orders 46 higher before the character test 1970',
            '0 0 2 1480',
            '0 0 4 402',
            '0 0 6 10',
            '0 2 0 48',
            '2 0 0 440',
            '2 0 2 60',
        ]
    print("Conductor 60. The dyadic twist has order eight, at most 2880 tuples.")


if __name__ == "__main__":
    run()
