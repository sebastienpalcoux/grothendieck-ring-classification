"""Two real modes bound a complex coefficient at conductor sixty."""
from fractions import Fraction as F

import oct60twosupport
from oct60base import root_bounds


def certificates():
    def high(x):
        return root_bounds(F(x))[1]

    b, c = F(1, 5), F(5, 8)
    price = 2*high(F(1, 15))*(2*high(1+b*b)+high(F(1, 4)+b*b))/3
    price += 2*b*high(F(1, 5))
    price += high(1+c*c)*(high(F(1, 12))+high(F(1, 60))) + (1-c)*high(F(1, 20))
    assert price < 1+b-F(1, 1250)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    certificates()
    oct60twosupport.verify()
    print('Conductor 60, class 1791. The two real modes leave 1362 tuples in 39 orders.')


if __name__ == '__main__':
    run()
