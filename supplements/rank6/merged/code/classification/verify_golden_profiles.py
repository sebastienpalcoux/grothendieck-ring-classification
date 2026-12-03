"""Golden small-codegree bookkeeping and the exceptional two equal ten-rows."""
from fractions import Fraction as F
from math import gcd
from functools import reduce
from verify_golden_common import rows
from verify_golden_common_finite import sqrtq

def capped_J(a,b,Jcap):
    s=1-F(1,a)-F(1,b)
    out=[]
    for L in range(5,2*Jcap+1,5):
        for y in range(1,L//2+1):
            if (L-y)%2 or 5*y*y>(2*Jcap-L)**2:continue
            N=(L*L-5*y*y)//4
            if N<=L or L*L%N or max(F(),s-F(L,N)-F(2,3500))**2+F(5*y*y,N*N)>F(1,5):continue
            out.append((L,y))
    return out

def repeated_ten():
    ct=[0,0,0,0]
    h=F(3,10)
    for rr in rows((10,0)):
        ct[0]+=1
        A,B=zip(*rr);x=(2*A[2],A[4],A[5]);y=(2*B[2],B[4],B[5])
        w=[x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3] for i in range(3)]
        if max(w)<=0:w=[-z for z in w]
        if min(w)<0:continue
        g=reduce(gcd,w);assert g
        v=(0,0,w[0]//g,w[0]//g,w[1]//g,w[2]//g)
        Q=sum(z*z for z in v); ct[1]+=1
        H=[(F(i<2,2)-F(2*a+b,10))/h for i,(a,b) in enumerate(rr)]
        if any(not vi and (hh<1 or hh.denominator>1 or hh==1 and (bb or abs(aa)!=1)) for vi,hh,(aa,bb) in zip(v,H,rr)):continue
        ct[2]+=1
        if sqrtq(1/(h*Q)) is not None or sqrtq(1/(5*h*Q)) is not None:ct[3]+=1
    return ct
if __name__=='__main__':
    tests={(9,9,14):[(10,2)],(18,18,8):[],(8,8,18):[(10,2),(15,3)],
           (7,7,25):[(10,2),(15,3)],(6,24,13):[(10,2)],(5,64,14):[(10,2)]}
    for t,expected in tests.items():
        assert capped_J(*t)==expected,(t,capped_J(*t))
    ct=repeated_ten()
    assert ct[-1]==0
    print('Six gap checks. Repeated golden ten-rows:',ct)
