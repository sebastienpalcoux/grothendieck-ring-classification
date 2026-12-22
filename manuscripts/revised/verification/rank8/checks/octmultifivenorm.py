"""The global-to-local ratios leave at most 232 assignments at valuation six."""
from octmultifivecase import verify_all


def run():
    verify_all()
    print("Conductor 120, valuation six. The ratio tests leave at most 232 assignments.")


if __name__ == "__main__":
    run()
