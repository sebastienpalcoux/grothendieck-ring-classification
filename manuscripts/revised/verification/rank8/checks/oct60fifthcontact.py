"""The second support test at five for the conductor-sixty tuple."""
from oct60separate import certificates
from oct60twosupport import verify


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    verify()
    print("Conductor 60. Separation at five leaves eight of the 142 tuples.")


if __name__ == "__main__":
    run()
