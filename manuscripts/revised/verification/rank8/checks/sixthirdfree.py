"""The positive irrational two-column test at conductor thirteen."""
from fractions import Fraction as F
from sixmode import columns


def run():
    rows = []
    for r,k,a,c,m,n,w,e,T,z in columns(13,13,F(46,1000),5000):
        if k%13 or k%3==0:
            continue
        rows.append((r,k,a,c,w,T,e,z))
    assert rows == [
        (9,13,11,-3,F(1,13),F(1,13),F(3,169),F(-3,169)),
        (117,104,88,-24,F(11,104),F(2,13),F(3,104),0),
        (117,104,66,-18,F(11,104),F(3,26),F(3,104),0)]
    print("Conductor thirteen, irrational",[row[:4] for row in rows])


if __name__=="__main__":
    run()
