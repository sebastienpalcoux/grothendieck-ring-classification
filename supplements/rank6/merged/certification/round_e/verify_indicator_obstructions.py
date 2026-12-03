"""Check the two multiplicative-sign obstructions over exact cyclotomic fields."""
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from pathlib import Path
import json
import runpy

ROOT = Path(__file__).resolve().parents[2] / "code"


def rank26():
    data = json.loads((ROOT/"classification/klein_rank26_reconstruction.json").read_text())
    fusion, vacuum = data["fusion_rules"], data["unit"]
    assert vacuum == 1 and all(data["duality"][k] == k for k in (8,24,25))
    srow = [list(map(Fraction, reversed(entry))) for entry in data["normalized_S"][vacuum]]
    twists = (12,0,0,12,21,0,12,21,4,16,8,20,5,5,13,13,6,6,18,18,9,9,12,0,18,0)
    indicators = []
    for k in (8,24,25):
        coefficient = [Fraction(0)] * 24
        for a,left in enumerate(srow):
            for b,right in enumerate(srow):
                shift = 2*(twists[a]-twists[b])
                for i,u in enumerate(left):
                    for j,v in enumerate(right):
                        coefficient[(i+j+shift)%24] += u*v*fusion[a][b][k]
        # Phi_24(z)=z^8-z^4+1.
        for d in range(23,7,-1):
            coefficient[d-4] += coefficient[d]
            coefficient[d-8] -= coefficient[d]
        assert not any(coefficient[1:8])
        indicators.append(coefficient[0])
    assert indicators == [1,-1,1] and fusion[8][24][25] == 4
    print("rank 26: labels 8,24,25; coefficient 4; indicators 1,-1,1")


def main():
    rank26()
    with redirect_stdout(StringIO()):
        model = runpy.run_path(str(ROOT/"verify_near40.py"))
    assert model["fusion"][1][1][4] == 8
    assert [model["indicators"][i,2] for i in (1,4)] == [(1,0),(-1,0)]
    print("rank 18: B=1, U=4; coefficient 8; indicators 1,-1")


if __name__=="__main__":
    if not __debug__: raise SystemExit("Run with assertions enabled.")
    main()
