"""Exact coefficient and rotation constraints for the Klein category, using Q(zeta_48)."""

import json
from itertools import product
from pathlib import Path

from sympy import QQ

here = Path(__file__).resolve().parent
file = next(p for p in
            (here / "klein_rank26_reconstruction.json",
             here / "source/classification/klein_rank26_reconstruction.json")
            if p.is_file())
data = json.loads(file.read_text())
fusion = data["fusion_rules"]
twist = (12,0,0,12,21,0,12,21,4,16,8,20,5,5,13,13,6,6,18,18,9,9,12,0,18,0)
K = QQ.cyclotomic_field(48)
z, one, zero = K.unit, K.one, K.zero
S = [[sum((K.convert(QQ(v))*z**(2*k) for k,v in enumerate(reversed(entry))),zero)
      for entry in row] for row in data["normalized_S"]]
i = z**12
t = z**3
sqrt2 = z**6 + z**42

def restriction(j, xy):
    return sum(fusion[a][xy][j] for a in (1,23,25))

def indicator(n, semion, fermion, xy=2):
    row = 0 if fermion else 1
    return sum((S[row][j]*z**((2*n*twist[j])%48)*
               (restriction(j,xy) + (-1)**semion*i**n*restriction(j,7-xy))
               for j in range(26)), zero)*(one/sqrt2)

for xy in (2,5):
    assert indicator(3,0,0,xy)==one
    assert indicator(3,1,0,xy)==i
assert indicator(2,1,0)==z**42 and indicator(2,1,1)==z**6
assert [indicator(4,g,e) for e,g in product((0,1),repeat=2)]==[4*one,zero,sqrt2,zero]
cap = (-indicator(2,1,0) + i*indicator(2,1,1))/2
assert cap==-z**42
quartic = [(-i if not e else i)*indicator(4,g,1-e)/sqrt2
           for e,g in product((0,1),repeat=2)]
assert quartic==[-i,zero,2*sqrt2*i,zero]
assert [tr/cap for tr in quartic]==[z**18,zero,2*one-2*i,zero]
spin_trace=(t**3+one/t)/sqrt2
assert spin_trace==t
spin_det=t**2
assert spin_trace**2==spin_det
assert (t*(i*t))==-(one/t**2)
print("Verified both cubic indicator orientations, the pointed square of Q, its cap phase, and the four quartic traces.")
