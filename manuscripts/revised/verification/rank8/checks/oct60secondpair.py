"""A four-label orbit and the adjacent parity at conductor sixty."""
from oct60twosupport import verify


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    verify()
    print("Conductor 60. The four-label argument leaves 204 tuples in 21 orders.")


if __name__ == "__main__":
    run()
