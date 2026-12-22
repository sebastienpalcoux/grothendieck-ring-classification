"""Tests of the regular orbit of nonunits when one active mode is eight."""
from pathlib import Path


def certificates():
    import octmultiregular
    octmultiregular.certificates()
    rows = Path(__file__).with_suffix('.txt').read_text().splitlines()
    assert len(rows) == 51
    for row in rows:
        octmultiregular.check_row(list(map(int, row.split())))


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Pair 23 516 111232 198 39952',
        'Pair 26 78 17328 21 4248',
        'Pair 27 496 139456 113 42096',
        'Signed 18768 18768 13456 13456 7136 7136 14752 205504',
        'Lifted 9072 21 1448 0 21315584 15392',
    ], output


def verify():
    import os
    from subprocess import run as execute, PIPE
    from tempfile import TemporaryDirectory
    import octmultisparse
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    source = Path(__file__).resolve().with_suffix('.cc')
    path = octmultisparse.records(2)
    with TemporaryDirectory() as d:
        exe = Path(d)/source.stem
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(source), "-o", str(exe)], check=True)
        result = execute([str(exe), str(path)], cwd=source.parent,
                         text=True, stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print("Conductor 120. Excluded nonunits on the three regular pairs involving eight.")


if __name__ == '__main__':
    run()
