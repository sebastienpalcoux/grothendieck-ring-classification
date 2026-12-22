"""The two primitive coefficients on the common support at 24,120."""
from functools import lru_cache


def check(output):
    lines=output.splitlines()
    assert lines==[
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Signed 801 61580 1021166 781390 744758 600782 600782 600782 600782',
        'Grid 2 14 4 -8 16 180 180 0 0 180 0',
        'Grid 4 8 0 -8 16 321864 0 0 0 0 321864',
        'Grid 4 8 4 -8 16 3510 3510 0 0 3510 0',
        'Grid 4 12 0 -6 16 1416 0 0 0 0 1416',
        'Grid 4 12 4 -6 16 1556 0 990 0 570 986',
        'Grid 6 6 0 -8 16 51696 0 0 0 0 51696',
        'Grid 8 0 0 -8 16 194028 0 0 0 0 194028',
        'Grid 8 0 0 -6 16 23808 0 0 23808 13680 10128',
        'Grid 8 0 4 -8 16 2724 1584 0 0 1584 1140',
        'Remaining 581258 7 380 332',
    ], lines


@lru_cache(maxsize=1)
def verify():
    import octmultiwaveblock
    octmultiwaveblock.records()


def run():
    verify()
    print("Conductor 120. At 24 and 120 the sharp coefficients leave 581258 assignments in seven profiles.")


if __name__=="__main__":
    run()
