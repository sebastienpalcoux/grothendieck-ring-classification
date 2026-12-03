"""All ordinary indicators of an exterior simple in the candidate Klein center."""
from fractions import Fraction
import json
from pathlib import Path

here = Path(__file__).resolve().parent
data_path = here / "klein_rank26_reconstruction.json"
if not data_path.is_file():
    data_path = here / "source" / "classification" / data_path.name
data = json.loads(data_path.read_text())
N = data["fusion_rules"]
S = data["normalized_S"]
twists = (12, 0, 0, 12, 21, 0, 12, 21, 4, 16, 8, 20, 5, 5, 13, 13,
          6, 6, 18, 18, 9, 9, 12, 0, 18, 0)

def restriction(generator, label):
    return sum(N[a][generator][label] for a in (1,23,25))

def reduce_cyclotomic(terms):
    # Phi_24(t) = t^8 - t^4 + 1.
    for i in range(len(terms)-1,7,-1):
        terms[i-4] += terms[i]
        terms[i-8] -= terms[i]
    return terms[:8]

for n in range(1,25):
    poly = [Fraction(0)]*24
    for label in range(26):
        for e,v in enumerate(reversed(S[1][label])):
            for shift in (-3,3):
                # Semion vacuum row 1/sqrt(2)=(z^3+z^-3)/2, z=zeta_24.
                for m,s in [(restriction(2,label),0), (restriction(5,label),6)]:
                    poly[(e+shift+(twists[label]+s)*n)%24] += Fraction(v)*m/2
    if n%2:
        a,b = ((1 if n%3==0 else (0 if n%8 in (1,7) else 2)),0)
    elif n%4==2:
        a,b=0,0
    else:
        a,b=4,(0 if n%8 else (3 if n%3==0 else 1))
    poly[0]-=a
    poly[3]-=b
    poly[21]-=b
    assert not any(reduce_cyclotomic(poly))
print("All 24 exterior indicators agree in Q(zeta_24).")
