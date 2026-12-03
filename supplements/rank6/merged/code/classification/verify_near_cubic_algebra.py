"""Check the S3 character for the cubic multiplication on the level-forty boson."""
from pathlib import Path
from runpy import run_path

parent = Path(__file__).resolve().parent
source = next(p / "verify_near40.py" for p in (parent, parent.parent)
              if (p / "verify_near40.py").is_file())
ns = run_path(str(source))
s, phases, fusion, den = [ns[k] for k in ("S","twist","fusion","DEN")]
B = 1

def braid_trace(insertion, n):
    coefficients = [0]*30
    for a in range(len(s)):
        for b in range(len(s)):
            mult = fusion[a][b][B]
            u,v = ns["mul"](s[insertion][a],s[0][b])
            ns["add_root_term"](coefficients,(mult*u,mult*v),n*(phases[a]-phases[b]))
    rational,*rest = ns["cyclotomic_reduce"](coefficients)
    assert not any(rest) and rational % den**2 == 0
    return rational//den**2

dimension, swap, cycle = fusion[B][B][B],braid_trace(B,2),braid_trace(0,3)
assert (dimension,swap,cycle) == (64,-8,16)
assert (dimension+3*swap+2*cycle)//6 == 12
assert (dimension-3*swap+2*cycle)//6 == 20
assert (dimension-cycle)//3 == 16
print("Cubic character (64, -8, 16); 12 invariants, 20 alternating lines, 16 standard copies.")
