"""Leading character obstruction at five on the two (8,24) orbits."""
from pathlib import Path


def check(output):
    import octmultieightangle
    lines = output.splitlines()
    octmultieightangle.check('\n'.join(lines[:6]))
    assert lines[6:] == [
        'Prime 5 60 375 4',
        'Prime 5 255 373 3',
    ], lines[6:]


def verify():
    import os
    from subprocess import run as execute, PIPE
    from tempfile import TemporaryDirectory
    import octmultisparse
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    import octmultieightangle
    octmultieightangle.certificates()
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
    print("Conductor 120. Checked the leading characters at five on the two orbits at (8,24).")


if __name__ == '__main__':
    run()
