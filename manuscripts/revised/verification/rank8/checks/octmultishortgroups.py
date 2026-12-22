"""Exact short-orbit test at conductor 120, dyadic valuation 13/2."""
from pathlib import Path

def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Pair and lattice tests 2024',
        'Pair 23 6129 545986 6129 6093 6093 4628 3580 3365 0 1223 498544',
        'Pair 26 1414 171045 1708 1390 1390 1107 793 740 0 383 289413',
        'Pair 27 4439 400473 4439 4439 4064 3039 2577 2068 0 336 114748',
    ], output


def verify():
    import os
    from subprocess import run as execute, PIPE
    from tempfile import TemporaryDirectory
    import octmultisparse
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    source = Path(__file__).resolve().with_suffix('.cc')
    path = octmultisparse.records(2)
    with TemporaryDirectory() as d:
        exe = Path(d)/source.stem
        execute([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                 str(source), '-o', str(exe)], check=True)
        result = execute([str(exe), str(path)], cwd=source.parent,
                         text=True, stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print('Conductor 120. Checked the short groups at the three pairs involving eight.')


if __name__ == '__main__':
    run()
