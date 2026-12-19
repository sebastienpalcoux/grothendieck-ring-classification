"""Short prefixes for a final rational codegree between 5000 and 999999."""
from fractions import Fraction as Q
from functools import cache

from goldenframes import scalars
from goldenhead import dispose, large

K = 5000
SETTINGS = (K, 50000, Q(93, 1000), Q(41, 1000), 60, Q(71, 100))


@cache
def records():
    S = list(scalars(SETTINGS))
    return len(S), sorted({(r[0], r[4]) for r in S})


def run():
    print("Golden field, two finite versions of the last-length bound")
    for k, h in ((2500, 2500), (K, 400)):
        r = Q(1, k)+Q(1, h)
        dispose(k, r, Q(2, k*k)/(Q(1, 10)-r), h)
    print("  preliminary records at H >= 50000", len(large(K, SETTINGS[1])))
    n, v = records()
    print("  scalar records and distinct prefixes with scale", n, len(v))


if __name__ == "__main__":
    run()
