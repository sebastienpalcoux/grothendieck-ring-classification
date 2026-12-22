"""Three equal coordinates at the pair (8,120), dyadic valuation 13/2."""
from pathlib import Path


def check(output):
    import octmultieightshort
    lines = output.splitlines()
    octmultieightshort.check('\n'.join(lines[:5]))
    assert lines[5:] == ['Projections 43 10', 'Residues 65536'], lines[5:]


def check_units(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'Seeds 65536 2048 131072',
        '7 196608',
        '3 2949120',
        '11 11354112',
        '241 595968',
        '31 10648',
        '5 3856',
        '29 11040',
        '41 3128',
        '13 104',
        '71 0',
    ], output


def verify():
    import os
    from subprocess import run as execute, PIPE
    from tempfile import TemporaryDirectory
    import octmultieightshort
    import octmultisparse
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    octmultieightshort.certificates()
    source = Path(__file__).resolve().with_suffix('.cc')
    path = octmultisparse.records(2)
    with TemporaryDirectory() as d:
        table = Path(d)/'coefficients.txt'
        for file, args, verify_output in (
            (source, [str(path), str(table)], check),
            (source.with_name(source.stem+'units.cc'), [str(table)], check_units)
        ):
            exe = Path(d)/file.stem
            execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                     str(file), "-o", str(exe)], check=True)
            result = execute([str(exe), *args], cwd=source.parent,
                             text=True, stdout=PIPE, check=True)
            verify_output(result.stdout)


def run():
    verify()
    print("Conductor 120. The three coefficient equations exclude the pair (8,120).")


if __name__ == '__main__':
    run()
