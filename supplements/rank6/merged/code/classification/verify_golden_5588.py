"""Parity, unit congruence and short-row restrictions at the golden (5,5,8,8) frames."""
from fractions import Fraction as F
from verify_quadratic_73_77 import frame,possible
from verify_quadratic_unit_orbits import admissible_parities
from verify_golden_four_profiles import signs


def run():
    p=(5,5,8,8);s=F(7,20)
    old,new=0,1
    while True:
        assert old%4 or not old%8
        old,new=new,(3*new-old)%8
        if (old,new)==(0,1):break
    assert (s-F(2,3500))*(1+4*F(12,7))-F(31,100)>F(9,4)
    assert F(320,3500)<F(31,100)**2 and F(9,4)**2>5
    seen=set()
    for gs,(h,v,r) in frame.search(p)[1]:
        Q=frame.dot(v,v)
        if not possible(s,Q,5,r) or not admissible_parities(s,Q,r,3):continue
        assert Q==28 and gs[0][0]==5 and gs[1][0]==1
        tau,difference=gs[1][1:]
        E=[(a+b)//2 for a,b in zip(tau,difference)]
        H=[(a-b)//2 for a,b in zip(tau,difference)]
        short=[]
        for a in range(-7,8):
            b=6-a;L=2+a*a+b*b
            if L<=64 and 8*a>=2*L-64 and all(
                    ((2*x+a*e+b*y).numerator%8==0) for x,e,y in zip(h,E,H)):
                short.append(a)
        assert short==[3,7]
        for nu in signs(gs,(5,8),h,v,Q,r,s):
            if frame.dot(h,nu)==F(12,7):continue
            assert frame.dot(h,nu)==F(2,7)
            seen.add((r,frame.dot(E,nu),frame.dot(H,nu)))
    assert seen=={(F(16,49),4,0),(F(33,49),6,-2)}
    print('Two golden (5,5,8,8) frames, indicator signatures and dyadic congruences verified.')

if __name__=='__main__':
    run()
