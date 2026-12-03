from fractions import Fraction as F
from itertools import product
from verify_quadratic_33_short import frame
from verify_quadratic_unit_orbits import admissible_parities
from verify_golden_four_endpoints import prefix_frames,sqrt_upper
from verify_golden_four_profiles import signs


def run():
    survivors=[]
    count=0
    bound_pass=set()
    for (N,Q,r),rows in prefix_frames((4,5,8),3500,(2,10),True).items():
        s=F(17,40)-F(1,N)
        D=max(F(3500),N*N*(s-F(1,3500)))
        T=s-2/D
        upper=sqrt_upper(F(5))*(1-2*T*T)
        fs=(4,5,8,N)
        for gs,h,v in rows:
            count+=1
            for nu in signs(gs,fs,h,v,Q,r,s):
                hval,vval=frame.dot(h,nu),frame.dot(v,nu)
                lower=T*abs(1+4*hval)-8*abs(vval)*sqrt_upper(1/(Q*D))
                if lower>upper:continue
                weights={f:frame.dot(g[1],nu) for f,g in zip(fs,gs) if f%5}
                B=2*sum(F(x,f)**2 for f,x in weights.items())
                if B>1 or (B==1 and 2*sum(F(x,f*f) for f,x in weights.items())!=s):continue
                bound_pass.add((N,Q,r))
                if admissible_parities(s,Q,r,3):
                    survivors.append((N,Q,r,nu,hval,vval,weights))
    assert count==38 and not survivors
    print('All 38 golden (4,5,8,N) frames with N through 3500 excluded. Additional unit tests:',len(bound_pass))


if __name__=='__main__':
    run()
