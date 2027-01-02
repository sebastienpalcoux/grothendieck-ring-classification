"""Cross-check implicit quartic steps against the supplied arithmetic data.
The main driver and the independent cyclotomic enumeration do not depend
on this script. An optional argument specifies the package root.
"""
from fractions import Fraction as Q
from collections import Counter
import sys
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
BASE=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/'baseline'/'arithmetic_certificate'))
from quartic_r23_fields import Field, ONE, rays, scale, minus
from quartic_r23_dimensions import Dimension, Pair, signed_dimensions
from quartic_r23_descent import trace_lattice,sphere,frames,odd_diagonals
from quartic_high import high_fields,phases,local,large_bound
def check_finite():
    K=Field((5,20,20))
    c=Counter()
    for w,n in rays(K,10**600,223,223):
        adj = K.adjugate(w)
        h,r = divmod(5*adj[0],11*n)
        if r or (n*h**4)%40**4: continue
        v=scale(w,h)
        if K.sign(minus(v,scale(ONE,10**60)))<=0:continue
        if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):continue
        if any(t%n for g in K.orbit(adj) for t in K.mul(w,g)):continue
        c['nominal']+=1
        W=Dimension(K,v,n*h**4)
        assert W.s==Q(11,20)
        if (K.sign(minus(v,scale(ONE,10**600)))>0 or
            any(K.sign(minus(g,scale(ONE,223)))>=0 or
                K.sign(minus(g,ONE))<=0 for g in K.orbit(v)[1:])):
            c['outside_strict_bounds']+=1
            c['D>P']+=int(K.sign(minus(v,scale(ONE,10**600)))>0)
            c['nonprincipal>=223']+=int(any(K.sign(minus(g,scale(ONE,223)))>=0 for g in K.orbit(v)[1:]))
            c['nonprincipal<=1']+=int(any(K.sign(minus(g,ONE))<=0 for g in K.orbit(v)[1:]))
        assert W.norm_lower()[1].denominator!=1
        c['U_j^2_nonintegral']+=1
    assert c['nominal']==2060
    print('Original finite quartic stage, restricted to one monomial',dict(c))
def check_bi():
    K=Field((8,12,24))
    D=Dimension(K,(526848,186240,152064,107520),21233664)
    fs=Pair(4,8,48,288,6)
    B,form,mul,star=trace_lattice(D,fs)
    cols=[w for w in sphere(B,form) if K.sign(minus(w[:4],ONE))>=0]
    valid=[]
    for v in frames(cols,form):
        if any(star(t) not in v for t in v):continue
        if odd_diagonals(v,lambda x,y:form(x,star(y)),mul,False) is None:continue
        l=[Q(48*K.mul(x,D.adj)[2],16*D.n) for x in [ONE]+[z[:4] for z in v]]
        assert all(x.denominator==1 for x in l)
        valid.append(sorted(map(int,l)))
    print("Coefficients of sqrt(12) in 48*d_i/D",valid)
    assert valid==[[-1,-1,-1,0,0,0,2]]
    O=D.energy(fs)
    n=D.norms(fs)
    cap=tuple(min(Q(4,d),Q(4,d)-2*u) for d,u in zip(K.ds,O))
    assert cap==(Q(13,48),Q(1,6),Q(1,6))
    table=Counter()
    partial=0
    for E,a in signed_dimensions(D):
        partial+=1
        if any(w>e for w,e in zip(E.squares,cap)):continue
        l=E.norm_lower()
        if any(r>t for r,t in zip(l,n)):continue
        v=K.orbit(a)
        for i,d in enumerate(K.ds,1):
            if (n[i]-l[i])%4 or (E.trace(v[i])-D.s)%1:continue
            table[d,str(E.s),str(E.squares[i-1])]+=1
    print('Signed dimensions',partial)
    for k,t in sorted(table.items()): print('Signed axes',*k,'multiplicity',t)
    assert partial==172 and sum(table.values())==11
    for (d,t,w) in table:
        t,w=Q(t),Q(w)
        if w+2*(D.s-t)*(Q(11,12)-t)>cap[K.ds.index(d)]: continue
        assert d==8 and t==Q(5,12)
        assert w+2*(D.s-t)*(2-D.s-t-Q(2,5))>cap[0]
        low=4/(1-D.s-Q(1,4))**2
        high=8/(w+2*Q(1,3)**2-cap[0])
        assert low==144 and high<=Q(2304,11)
        assert [i for i in range(144,210) if i%72==0]==[144]
def check_fields():
    # Distinct dimensions and codegree profile survivors at small conductors
    F=high_fields()
    print('Coarse quartic fields',len(F))
    assert len(F)==36
    a=max(large_bound(ds,h) for ds in F for h in (ds if ds[1]!=ds[2] else ds[:1]))
    assert a<Q(3774,1000)
    print('Worst mixed target bound before terms in F_+',a)
    for ds in F:
        if ds[1]==ds[2]:assert ds[0] in (5,8,17)
    assert local((5,15,15),2)==(1,4)
    assert local((5,20,20),2)==(2,2)
    assert local((5,35,35),2)==(1,4)
    assert local((5,20,20),3)==(1,4)
    assert local((5,15,15),3)==(2,2)
if __name__=='__main__':
    check_fields()
    check_bi()
    check_finite()
