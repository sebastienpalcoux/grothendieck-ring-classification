"""Cyclotomic, subring, and cubic-indicator tests at four quartic traces."""
import pickle
import numpy as np
import sympy as sp
from paths import cache_file
from quartic_data import meta

def check():
    # A faithful cyclic quartic character squaring to the character of conductor
    # eight has 2-adic conductor at least sixteen. At 13056, three also ramifies.
    from verify_quartic_600 import roots_cache,recip,times,val,sub,T,groups,partitions
    for alpha,group,limit in (((6528,81408,294912),3,28),((48960,512640,1658880),2,16)):
        g=groups[group]
        q=[recip(times(v,val(2))) for v in roots_cache(alpha)]
        a=sub(q[0],q[g[1][0]]); b=sub(q[g[0][0]],q[g[2][0]])
        assert (times(a,a)[0]+times(b,b)[0])*limit>T
    assert not any((z**4-97920*z**3+2050560*z*z-13271040*z+26542080)%31==0 for z in range(31))
    # The two trace-10880 tables share their third-indicator obstruction.
    I=sp.eye(4)
    t=sp.Matrix([[0,0,0,-50],[1,0,0,0],[0,1,0,20],[0,0,1,0]])
    deft=(t*t-10*I)*t.inv()
    D=(-1120,-272,384,sp.Rational(464,5))
    B=sp.Matrix([[1,-5,0,-2],[0,-1,0,-1],[0,sp.Rational(8,5),sp.Rational(1,5),sp.Rational(3,5)],[0,sp.Rational(2,5),0,sp.Rational(1,5)]])
    def ev(c,t):return sum((z*t**i for i,z in enumerate(c)),sp.zeros(4))
    for vs,a,b,dc,mu,tensor in pickle.load(open(cache_file('qt10880_rings.pkl'),'rb')):
        Y=ev(B*sp.Matrix(vs[3]),t)
        assert ((ev(D,deft).inv()-ev(D,t).inv())*Y).trace()==9
        N=np.array(tensor).reshape(6,6,6)
        assert N[3,3,0]==1 and N[3,3,3]==6
    # At 63104 inverse Frobenius at 3 negates both sqrt2 and sqrt17.
    for f,g,p,ds,a,b,d,mu,ten in meta(63104):
        N=np.array(ten).reshape(6,6,6)
        dual=[next(j for j in range(6) if N[i,j,0]) for i in range(6)]
        nu=[int(i==0)+sum(4*z*w*(k-1)*h for z,w,k,h in zip(ds[i],p,(1,-1,-1,1),(1,f,g,f*g))) for i in range(6)]
        assert any(nu[i]>N[i,i,dual[i]] for i in range(6))
    for k,(f,g,p,ds,a,b,d,mu,ten) in enumerate(meta(48960)):
        if k in (2,3):continue
        N=np.array(ten).reshape(6,6,6)
        def close(S):return all(not N[i,j,l] for i in S for j in S for l in set(range(6))-set(S))
        if k<2:
            assert close((0,2,3)) and ds[2]==(0,1,0,0) and tuple(N[2,2])==(1,0,0,1,0,0)
        else:
            assert close((0,2,3,4)) and ds[2]==ds[3]==(2,0,1,0)
    print('Quartic subcategory, third-indicator and conductor checks verified.')
if __name__=='__main__':check()
