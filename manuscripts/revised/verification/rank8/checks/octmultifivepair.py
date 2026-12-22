"""Two active modes with the shared computation at valuation six."""
from octmultifivecase import verify_all


def run():
    verify_all()
    print("Conductor 120, valuation six. The paired test leaves 14092 assignments on 194 orders.")


if __name__ == "__main__":
    run()
