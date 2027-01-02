"""§§16.8-9. Build the two exceptional tables as printed, independent of the
frame routines. Match them up to relabelling, check the equalities used
in the center obstruction and the rational twelve-label test.
"""
from number import qfield,character_check
from itertools import product,permutations
from fractions import Fraction as Q
from functools import cache
from math import isqrt
I=range(7)
E=[[int(i==j) for i in I] for j in I]
K=qfield(5)
def conj(x):return (x[0],-x[1])
def tr(x):return 2*x[0]
def norm(x):return x[0]**2-5*x[1]**2
def ratio(a,b):return K.mul(a,K.inv(b))
d=[K.one,(8,4),(8,4),(9,4),(5,2),(5,2),(10,4)]
D=(720,320)
dp=list(map(conj,d))
assert K.scale(d[3],80)==D and tr(K.inv(D))==Q(9,40)
assert K.mul(d[1],d[1])==K.scale(D,Q(1,5))
assert ratio(D,K.mul(d[4],d[4]))==K.const(16)
@cache
def twins(which):
    star=[0,1,2,3,5,4,6] if which==8 else list(I)
    S=[(K,D,d),(K,conj(D),dp)]
    for s in (1,-1):S.append((K,(5,0),[K.one,(Q(1,2),Q(s,2)),(Q(1,2),-Q(s,2)),(-1,0),K.zero,K.zero,K.zero]))
    if which==8:
        A=qfield(-2)
        S.append((K,(8,0),list(map(K.const,[1,0,0,1,1,1,-2]))))
        for s in (1,-1):S.append((A,(8,0),[A.one,A.zero,A.zero,A.one,(-1,s),(-1,-s),A.zero]))
    else:
        assert which==4
        S.append((K,(4,0),list(map(K.const,[1,0,0,1,-1,-1,0]))))
        for s in (1,-1):S.append((K,(16,0),list(map(K.const,[1,0,0,1,1+2*s,1-2*s,-2]))))
    def coeff(i,j,k):
        v={}
        for A,f,R in S:
            b=A.mul(R[i],R[j],R[star[k]],A.inv(f))
            v[A]=A.add(v.get(A,A.zero),b)
        assert all(not q for p,q in v.values())
        x=sum(p for p,q in v.values())
        assert not x%1 and x>=0
        return int(x)
    N=[[[coeff(i,j,k) for k in I] for j in I] for i in I]
    assert N[0]==E and all([v[0] for v in N[i]]==E[star[i]] for i in I)
    for A,f,R in S:
        character_check(A,N,R)
        assert A.add(*(A.mul(R[i],R[star[i]]) for i in I))==f
    assert N[3][3]==[1,4,4,4,2,2,4] and N[1][1]==[1,4,3,3,2,2,4] and N[2][2]==[1,3,4,3,2,2,4]
    assert all(N[i][star[i]][1] for i in (4,5,6))
    for b in range(3,127,2):
        U=[i for i in I if b>>i&1]
        assert any(star[i] not in U for i in U) or any(N[i][j][k] for i in U for j in U for k in I if k not in U)
    for i in I:
        v=ratio(D,K.mul(d[i],d[i]))
        assert K.integral(ratio(D,d[i]))
        assert (v in [f for _,f,R in S]) == (which==4 or i not in (4,5,6))
    if which==4:
        V=[0,2,2,2,1,1,2]
        assert N[1][4]==V and N[3][4]==[a+b for a,b in zip(V,E[4])]
        assert N[1][2]==[2*a-b-c for a,b,c in zip(V,E[1],E[2])]
        assert all(N[6][j][i]==2*N[4][j][i] for j in I for i in [1,2])
        # Balancing XY. Variables A=theta_I+theta_J=-(1 +- r)/2, P=1.
        for epsilon in (1,-1):
            A=(-Q(1,2),Q(epsilon,2))
            W=ratio(K.scale(K.add(K.mul(d[1],A),d[3]),-2),d[4])
            assert W in [(-6,0),(2,0)]
    print('Twin with static',which,'inverted. Simple, all global quotients pass. Modular obstruction identities hold.')
    return N

def match_actual(R,fs):
    T=twins(4 if 4 in fs else 8)
    for q in permutations(range(1,7)):
        p=(0,)+q
        if all(R[i][j][k]==T[p[i]][p[j]][p[k]] for i,j,k in product(I,repeat=3)):
            print('Independent frame order to displayed twin',p)
            return p
    raise AssertionError(fs)

def extra():
    # The two primitive fifth roots with v support: four squares each.
    # Nonnegative integer partitions, conjugate count, and q-pair sums.
    assert [h for h in range(-2,3) if h%2 and 2*h*h<=2]==[-1,1]
    # 50=34+4*4 by fifth-root averaging, 34-26=8 at twist 1.
    assert 34-2*2**2-2*3**2==8
    assert 2*tr(K.inv(D))+6*Q(1,5)==Q(33,20)
    assert Q(8,5)-Q(33,20)==-Q(1,20)
    # If u=2 on an extra, expand normalized dimension t=80q.
    for p,l in product(range(3),repeat=2):
        b=K.add(K.scale(d[1],2*p+2),K.scale(d[3],p),K.scale(d[4],l))
        assert ratio(b,d[3])==(5*l-15*p-16,2*(4*p+4-l))
    assert not any(16%j==16%(j+2)==0 for j in range(4,17))
    assert norm((-1,2))==-19
    # At p=0 distinct simple lifts. Check coefficients also at even p=2.
    for p,u in product([0,2],[1,-1,2]):
        b=K.add(K.scale(d[1],2*p+u),K.scale(d[3],p),K.scale(d[4],3*p))
        assert ratio(b,d[3])==(-8*u,2*(p+2*u))
    # Two Verlinde multiplicities and the final impossibility.
    c=tr(D)*Q(1,40)**2+20*Q(2,5)**2-160*Q(9,40)**2
    e=tr(d[1])*Q(1,40)-Q(4,5)-80*Q(9,40)*Q(1,5)
    assert c==e==-4 and 2*(-e)+(4*4+c)//2 < 4*(2+4+4-2*4)-2*c
    print('Twins, central counts',c,e,'capacity 14 < 16')
def rational12(static,signs,s):
    f,h,x,y=next(u for u in static if u[1]==12)
    assert f==1 and s==Q(7,24) and all(sum(i*j for i,j in zip(x,v))==8 for v in signs)
    assert (2*s-Q(1,12))/3==Q(1,6)!=Q(1,12)
    print('Rational 12, indicator evaluation 8, conflicting 1/6 and 1/12')
if __name__=='__main__':
    twins(4);twins(8);extra()
