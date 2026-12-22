"""The signed fourth rotation on the conjugate pair of conductor twenty."""
from functools import lru_cache
from pathlib import Path
import os
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import oct60energy
from oct60base import mul, roots, signature, units, r, Y, phi


def extra():
    # The projective signs of the 512 products in the nine-factor list.
    intervals = list(roots())
    t = (-5,) + tuple(2*x for x in phi[1:])
    rows = []
    def sig(x):
        s = signature(x, intervals)
        return min(s, 255-s)
    types = {sig(r): 1, sig(mul(t, r)): 2, sig(t): 4}
    assert len(types)==3
    for i in range(512):
        a = (1,)
        for j, e in enumerate(units+(r, Y)):
            if i >> j & 1:
                a = mul(a, e)
        if i in (262, 263, 511):
            # The unit part at five, with Y removed.
            u = (1,)
            for j, e in enumerate(units+(r,)):
                if i >> j & 1:
                    u = mul(u, e)
            w = (1,)
            for _ in range(12):
                w = tuple(c % 5 for c in mul(w, u, (-3,0,1)))
            assert w == ((4 if i == 511 else 1),0)
        s = sig(a)
        if not s:
            continue
        neg = all(((s >> j) ^ (s >> (7-j))) & 1 for j in range(4))
        rows.append((i, types.get(s, 8), int(neg)) + tuple(x % 16 for x in a))
    assert all(len(row) == 11 for row in rows)
    return str(len(rows))+'\n'+''.join(' '.join(map(str, u))+'\n' for u in rows)

def check(transcript):
    lines = transcript.splitlines()
    assert lines.count("Column residues 1024 4 64 1024 1024") == 1
    expected = [
        "Support 500 19 148 470 3432 1856 732 632",
        "Two modes 162 1362 39", "Two five 1162 31",
        "Real pair 144 6 12 28 8 8 1106 29",
        "Mixed square 30 12 126 10 1094",
        "Fifth orbit 24 52 20 12 0 0 4 8 30 8 998 29",
        "Phase pair 1 4 3 0 0 2 0",
        "Phase pair 2 4 2 20 4 120 2",
        "Phase pair 2 4 4 0 0 2 0",
        "Phase pair 3 4 3 0 0 2 0",
        "Phase pair 4 2 2 48 60 8 0",
        "Phase tests 19 740 29",
        "Four entries 24 6 2 716 29",
        "Level three 4 2 1 712 29",
        "Quarter 0 4 4 44 12 32 0",
        "Quarter 2 4 2 192 30 20 2",
        "Quarter 2 4 4 2 2 0 0",
        "Quarter 3 3 3 42 20 0 0",
        "Quarter 3 4 3 2 2 0 0",
        "Quarter total 594 28",
        "Shared total 592 28",
        "Contact order 17 16 0 129 263",
        "Contact order 20 24 0 129 263",
        "Contact order 30 32 0 120 128 263",
        "Contact order 31 4 0 120 128 263",
        "Contact order 33 12 8 120 128 129 262 263 510",
        "Contact order 38 54 0 120 128 263",
        "Fifth contact 130 4 458 26",
        "Column orbits 6119594 11635 24",
        "Fourth total 450 26",
        "Four phases 236 98 92 260 22",
        "Six norm 70 12 28 32 220 21",
        "Second pair 16 2 204 21",
        "Period 2 202 21",
        "Two angles 4 8 190 19",
        "Dichotomy 2 188 19",
        "Contact norm 16 172 11",
        "Contact pair 6 166 10",
        "Full orbit 6 160 9",
        "Transitive support 8 152 9",
        "Double budget 4 148 9",
        "Contact cost 10 138 9",
        "Contact steps 6 132 9",
        "Second real component 14 118 9",
        "Imaginary pair 16 4 8 2 88 9",
        "Pure pairs 34 4 50 5",
        "Two supports 2 4 24 20 4",
        "Joint separation 8 12 3",
        "Projection costs 4 2 6 3",
        "Indicator contact 2 4 2",
        "Split support 219 104 336 286 34 9 33 2 2 1",
        "Final orbits 312 583 18 38 17 10156 122 45 24 2 0"]
    assert lines[-len(expected):] == expected


@lru_cache(maxsize=1)
def verify():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    data = oct60energy.inputs()+extra()
    source = Path(__file__).resolve().with_name("oct60unitary.cc")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"oct60squaremix"
        execute([os.environ.get("CXX","c++"),"-std=c++17","-O3",
                 str(source),"-o",str(exe)],check=True)
        result = execute([str(exe)],input=data,text=True,stdout=PIPE,check=True)
    check(result.stdout)


def run():
    verify()
    print("Conductor 60, class 1791. Two disjoint supports of four in 500 tuples. Separation at three and five in 470.")


if __name__ == "__main__":
    run()
