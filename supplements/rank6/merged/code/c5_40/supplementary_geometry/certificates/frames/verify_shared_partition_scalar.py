"""Exact scalar exclusion for the incompatible shared-frame partition.

All calculations use Q(sqrt(5)); a and b themselves have a common
denominator delta, delta^2=15-6sqrt(5), so only a^2,b^2,ab are needed.
This checks the last algebraic step, not the existence of a category.
"""
from fractions import Fraction as F
from pathlib import Path
import json


def E(x):
    return x if isinstance(x, tuple) else (F(x), F(0))


def add(x,y):
    a,b=E(x);c,d=E(y)
    return a+c,b+d


def neg(x):
    a,b=E(x)
    return -a,-b


def mul(x,y):
    a,b=E(x);c,d=E(y)
    return a*c+5*b*d,a*d+b*c


def inv(x):
    a,b=E(x);n=a*a-5*b*b
    return a/n,-b/n


sqrt5=(F(0),F(1))
delta2=add(15,mul(-6,sqrt5))
numerator=add(7,mul(-3,sqrt5))
b2=inv(delta2)
a2=mul(mul(numerator,numerator),b2)
ab=mul(numerator,b2)
h2=add(1,neg(add(a2,b2)))
assert h2==add(F(-8,3),mul(F(4,3),sqrt5))
required_lhs=add(add(b2,mul(4,a2)),add(mul(4,ab),mul(5,h2)))
assert required_lhs==add(F(5,3),mul(F(2,3),sqrt5))
assert required_lhs!=E(1)

report=dict(passed=True,
    unwanted_branch_h_squared='(-8+4sqrt(5))/3',
    charge_zero_required_value='1',
    unwanted_branch_value='(5+2sqrt(5))/3',
    scope='Exact scalar contradiction for one shared-frame sign branch.')
print(json.dumps(report,indent=2))
Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
