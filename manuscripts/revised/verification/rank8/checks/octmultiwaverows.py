"""The projected rows on the common support at 24,120."""


def check(output):
    assert output.splitlines() == [
        'Projected 17018 4526618 1629742 1240906 471504 1631',
        'Support 4 8 0 -8 16 321864 57816 57816 57816 0 50688 57816 0',
        'Support 4 12 0 -6 16 1416 1416 1416 0 0 0 0 0',
        'Support 4 12 4 -6 16 986 950 950 0 0 0 0 0',
        'Support 6 6 0 -8 16 51696 10800 10800 10800 0 10800 10800 0',
        'Support 8 0 0 -8 16 194028 90732 90732 15516 0 15516 13932 0',
        'Support 8 0 0 -6 16 10128 9360 9360 0 0 0 0 0',
        'Support 8 0 4 -8 16 1140 1140 960 1140 0 0 0 1596',
        'Left 85272 87 70',
    ], output


def run():
    from octmultiwavepeak import verify
    verify()
    print("Conductor 120. The common support at 24 and 120 leaves 85272 assignments in four profiles.")


if __name__ == "__main__":
    run()
