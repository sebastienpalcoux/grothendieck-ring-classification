"""Verify the height-independent odd diagonal coefficients in the two seven-row frames."""
from fractions import Fraction as F
from verify_quadratic_73_77 import frame,possible


def run():
    profile=(4,7,7,8)
    s=1-sum(F(1,f) for f in profile)
    assertions={
        F(325,361):((0,2,1,0,2,1),(0,2,-1,-2,2,1)),
        F(36,361):((0,1,1,0,3,1),(0,1,2,-2,-1,2)),
    }
    seen=set()
    for groups,(h,v,r) in frame.search(profile)[1]:
        Q=frame.dot(v,v)
        if not possible(s,Q,8,r):
            continue
        seen.add(r)
        witnesses,difference=assertions[r]
        assert groups[-1][0]==1 and groups[-1][2]==difference
        for j in (0,1,2,4,5):
            i=witnesses[j]
            assert v[i]*v[j]%2==0
            coeff=s*h[i]**2*h[j]+(h[j]*v[i]**2+2*h[i]*v[i]*v[j])/Q
            for f,(disc,a,b) in zip((4,8,7),groups):
                norm=a[i]**2*a[j]
                if disc:
                    assert disc==1
                    norm+=b[i]**2*a[j]+2*a[i]*b[i]*b[j]
                coeff+=F(norm,4*f if disc else f)
            coeff+=r*v[i]**2*v[j]
            assert coeff.denominator==1 and int(coeff)%2==1
    assert seen==assertions.keys()
    print('Ten height-independent odd coefficients in the two seven-row frames verified.')

if __name__=='__main__':
    run()
