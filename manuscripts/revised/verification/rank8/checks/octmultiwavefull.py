"""The single orbit with even dimension on the common support at 24,120."""


def check(output):
    assert output.splitlines() == ["Full 1140 14 380 532", "Pairs 84132 63 56"], output


def run():
    from octmultiwavepeak import verify
    verify()
    print("Conductor 120. At 24 and 120 the full orbit test leaves 84132 assignments on 63 orders.")


if __name__ == "__main__":
    run()
