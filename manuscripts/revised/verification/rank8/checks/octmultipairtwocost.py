"""Two weighted bounds on the doubled group, valuation seven at 120."""
from fractions import Fraction as Q

from octmultipairquartercost import upper

WITNESS = (
    (562078532, 52102992, 166073846, 15551619, 80873190, 86828519, 71128511,
     79520836, 104372112, 160208607, 114116791),
    (626046497, 68766239, 219364198, 20541877, 80515616, 86785212, 70660561,
     79613206, 104667741, 160208607, 114522796),
)


def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    weights = ((0, 0, 15, 28, 13, 45, 13, 13), (0, 20, 15, 28, 0, 0, 0, 0))
    for i, cap in enumerate((403, 157)):
        assert upper(tuple(Q(a, 2) for a in weights[i]), WITNESS[i]) < Q(cap, 10**4)-Q(1, 10**7)


def run():
    verify()
    print("Conductor 120. Two costs on the doubled group below .0403 and .0157.")


if __name__ == '__main__':
    run()
