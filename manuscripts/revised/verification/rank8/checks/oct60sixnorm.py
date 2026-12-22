"""Second-rotation parity and short columns at conductor sixty."""
from oct60twosupport import verify


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    verify()
    print("Conductor 60. Parity and four columns of squared norm six leave 220 tuples in 21 orders.")


if __name__ == "__main__":
    run()
