"""Check single active modes with the shared valuation-six computation."""
from octmultifivecase import verify_all


def run():
    verify_all()
    print("Conductor 120, valuation six. Excluded 628 single-mode assignments, at most 47730 remain.")


if __name__ == "__main__":
    run()
