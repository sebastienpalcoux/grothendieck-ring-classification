"""Exact joint test on four phases at conductor sixty."""
from oct60twosupport import verify


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    verify()
    print("Conductor 60. Joint congruences on four phases leave 260 tuples in 22 orders.")


if __name__ == "__main__":
    run()
