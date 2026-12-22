"""Check the four second-rotation bounds used in octmultifiveodd.cc."""
from pathlib import Path
from octmultifivecontactbound import check_line


def verify():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    rows = Path(__file__).with_name('octmultifiveodd.txt').read_text().splitlines()
    assert len(rows) == 4
    for line in rows:
        check_line(list(map(int, line.split())))
    return len(rows)


def run():
    print('Primitive saturation certificates', verify())


if __name__ == '__main__':
    run()
