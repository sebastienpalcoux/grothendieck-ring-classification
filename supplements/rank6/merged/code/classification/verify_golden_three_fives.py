"""Exact end checks in the golden (5,5,5,N) exclusion."""
from fractions import Fraction as F
from math import isqrt


def run():
    assert [5*b*b for b in range(1,11) if b%5 in (2,3)]==[20,45,245,320]
    actual={}
    for N in (20,45,245,320):
        bound=isqrt(N)
        actual[N]={(a,u,w) for a in range(-bound,bound+1) if a%5==4
                   for u in range(-bound,bound+1) if u%5==1
                   for w in [2*a-1-u] if w%5==1 and u<=w
                   and 1+2*a*a+(a+1)**2+u*u+w*w==N}
    assert actual=={20:{(-1,-4,1)},45:set(),245:set(),320:{(-1,-14,11)}}
    for N,D,t,err in [(600,100000,F(397,1000),F(107,1000)),
                      (320,40000,F(396,1000),F(39,1000))]:
        s=F(2,5)-F(1,N)
        assert s*N*N-2/s>D and s-F(2,D)>t
        if N==600:
            assert F(5,N)<F(92,1000)**2 and F(20,D)<F(15,1000)**2
        else:
            assert F(20,D)<(err-F(5,N))**2
        assert 5*t-4*err>0 and (5*t-4*err)**2>5*(1-2*t*t)**2
    print('Four short-row shells and both golden two-moment contradictions verified.')

if __name__=='__main__':
    run()
