"""Generate rational outer enclosures of the three Hecke-mode factors."""
from fractions import Fraction as F
from math import isqrt
import sys
# The normals approximate equally spaced directions; rational half-angle
# parametrization gives unit length exactly, independent of the chosen spacing.
TANGENTS=(0,79,158,240,325,414,510,613,727,854)
R=14000
K=12*R
def invsqrt(d):
    T=10**14
    lo=F(isqrt(T*T//d),T)
    return lo,lo+F(1,T)
def polygon():
    ns=[]
    for t in TANGENTS:
        t=F(t,1000);ns.append(((1-t*t)/(1+t*t),2*t/(1+t*t)))
    alln=[]
    for it in range(4):
        alln+=ns
        ns=[(-y,x) for x,y in ns]
    # Tangent intersections form a polygon containing the unit disk.
    return [((x+z)/(1+x*z+y*w),(y+w)/(1+x*z+y*w))
       for (x,y),(z,w) in zip(alln,alln[1:]+alln[:1])]
def rotate(z,h):
    x,y=z
    for k in range(h%6):
        x,y=(x-y)/2,(3*x+y)/2
    return x,y
def build():
    modes=[]
    for h,f in [(3,5),(2,7),(1,35)]:
        P=polygon() if h!=3 else [(F(1),F(0)),(F(-1),F(0))]
        bounds=[invsqrt(f),tuple(3*u for u in invsqrt(3*f))]
        base=[]
        for p in P:
            xy=[]
            for x,(lo,hi) in zip(p,bounds):
                k=round(R*x*(lo+hi)/2)
                assert max(abs(x*lo-F(k,R)),abs(x*hi-F(k,R)))<F(51,100*R)
                xy.append(F(k,R))
            base.append(xy)
        if h!=3:
            for i,(x,y) in enumerate(base):
                v,w=base[(i+1)%len(base)]
                assert all((v-x)*(z-y)-(w-y)*(t-x)>0 for j,(t,z) in enumerate(base)
                    if j not in (i,(i+1)%len(base)))
        atoms=[]
        for a,b in [(1,1),(F(-1,2),1),(0,-1)]:
            for x,y in base:
                rot=[rotate((x,y),h*j)[0] for j in range(6)]
                gain=F((1 if h==3 else 2)*K,6)
                row=[a*gain*t for t in rot]+[b*gain*t for t in rot[1:]+rot[:1]]
                assert all(t.denominator==1 for t in row)
                atoms.append(list(map(int,row)))
        modes.append(atoms)
    return modes
if __name__=='__main__':
    modes=build()
    # With error delta=6/K on every recovered coordinate, bound the
    # change in the five positive-denominator quadratic ratios.
    d=F(6,K)
    drift=5*((2*F(11,20)*d+d*d)/(F(1,10)-d)+F(11,20)**2*d/(F(1,10)*(F(1,10)-d)))
    # Absolute perturbation of w/t with positive t and |w|<=.55.
    ratio_drift=(d+F(11,20)*d/F(1,10))/(F(1,10)-d)
    assert ratio_drift<F(3,1000)
    assert F(19735,10000)+drift < F(1982,1000)
    assert 6-F(1982,1000) > (2+F(1,10000))**2
    assert F(6,10**8)<F(42,K)**2
    assert F(1,10**8)+d<F(7,K)
    with open(sys.argv[1],'w') as f:
        print(K,*(len(a) for a in modes),file=f)
        for m in modes:
            for p in m:print(*p,file=f)
