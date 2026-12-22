"""The angular tests at conductors twelve and eight leave at most 632 assignments."""
from octmultifivecase import verify_all


def run():
    verify_all()
    print("Conductor 120, valuation six. The angular tests leave at most 632 assignments on 33 orders.")


if __name__ == "__main__":
    run()
