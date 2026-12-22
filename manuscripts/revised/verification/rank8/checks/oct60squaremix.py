"""A common dyadic projection and a mixed square."""
from oct60twosupport import verify
import oct60twofive


def run():
    oct60twofive.certificates()
    verify()
    print("Conductor 60, class 1791. The mixed square leaves 126 tuples for the pair at twenty, 1094 tuples in 29 orders in total.")


if __name__ == "__main__":
    run()
