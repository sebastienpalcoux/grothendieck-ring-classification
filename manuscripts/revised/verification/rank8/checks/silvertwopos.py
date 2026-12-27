"""A positive four under the two large multiplier bounds, at discriminant eight."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement as reps
from math import isqrt
from silverfour import minimum
from silverdata import primitive
from silvertwojoin import stat as values
from silvertwoordinary import candidates,spectrum


def feasible(x,z,m,r,a,cap=0,u=None):
    """One rational weight on the two signs, one on the asserted lower bound for O."""
    M=Q(1,4*m)
    eps=Q(102,10000)
    v=1-r*r
    def cost(t,p):
        c=(1-a)*Q(678,10)*t*t+2*a*cap
        c+=v*((Q(1,2)-t)**2-M+t*t+p*p+(x-t-p)**2)-Q(14,10**6)
        if u is None:
            return c+max(Q(0),z+r*x-eps)**2/3
        y=(1+r)*p-u
        return c+Q(98,100)*(y*y+(z+r*x-y)**2/2)-49*eps**2
    return minimum(cost)<=Q(1,2)


def options():
    z0=[]
    for m in range(1,71):
        for a in range(1,m):
            if a*a-m<0 or 2*isqrt((a*a-m)//2)**2!=a*a-m:continue
            if Q(m-a,2*m)<Q(86,1000):z0.append((m,a))
    assert z0==[(28,26),(49,43)]
    initial=[]
    for g in range(4,64):
        if isqrt(g)**2!=g and isqrt(2*g)**2!=2*g:continue
        x=Q(3,4)-Q(1,g)
        for a,b,z,p,d,D in values((4,g)):
            if a!=2 or z<=0 or not feasible(x,z,28,Q(1,5),0):continue
            initial.append((g,b))
            assert x+z>=Q(3,4) and (g==4 or b>=1)
            assert not feasible(x,z,28,Q(1,5),Q(17,25),Q(46,1000))
            for inside in ((0,1) if g!=4 else (0,)):
                u=0 if inside else Q(b-1,g)
                assert not feasible(x,z,28,Q(1,5),Q(17,25),Q(425,10000),u)
                if not all(feasible(x,z,71,Q(3,25),0,0,t) for t in (None,u)):continue
                if inside:
                    assert not feasible(x,z,71,Q(4,25),Q(8,25),Q(11,1000),u)
                elif g==18:
                    assert not feasible(x,z,71,0,Q(3,5),Q(30,1000))
                else:
                    assert not feasible(x,z,71,Q(1,5),Q(17,25),Q(39,1000),u)
                yield g,b,inside
    assert sorted(initial)==[(4,0),(8,2),(16,4),(16,6),(18,6),(18,8),(32,12),(32,14),(36,14)]


def mass(A):
    return sum(Q(1,v) for v in A)


def stat(r,c,a=8):
    if not c:
        yield ()
        return
    for g in range(a,1025,2):
        if Q(c,g)<=r:break
        for tail in stat(r-Q(1,g),c-1,g):
            yield (g,)+tail


def one():
    # 1 pair and 4+6
    for A in stat(Q(7,12)-Q(174,1000),4):
        s=Q(7,12)-mass(A)
        if s>0:yield s,(6,)+A,0
    # block sizes 6+2 at g=8
    for A in stat(Q(1,2)-Q(105,1000),4):
        s=Q(1,2)-mass(A)
        if s>0:yield s,(4,)+A,0
    # 5+3, g=8,16,32
    for A in stat(Q(1,2)-Q(198,1000),4):
        s=Q(1,2)-mass(A)
        if s<=0 or s.denominator%4:continue
        if any(v%4 and A.count(v)==1 for v in A):continue
        if not any((Q(1,4)+Q(1,u)+Q(1,v)).denominator%2 for u,v in combinations(A,2)):continue
        yield s,(4,)+A,0


def two():
    for i,j in reps(range(8,36,2),2):
        x=Q(1,2)-Q(1,i)-Q(1,j)
        for b in range(2,24):
            s=x-Q(1,b)
            if s<=0 or Q(9998,10000)*s*s+Q(1,2*b*b)>=Q(39,1000):continue
            yield s,(4,i,j),b


def run():
    print("Eight, positive four. Static tests",list(options()))
    assert min(primitive(n)for n in range(121,161))>2000**2
    for key in (one,two):
        L=sorted(set(key()))
        A=sorted(set(z[:4] for z in candidates(L) if z[2]%2 and (z[0]-z[1])%2==0))
        print("  ordinary",key.__name__,len(L),max(s.numerator for s,gs,j in L),len(A))
        assert not any(list(spectrum(k,n,e,q)) for n,e,q,k in A)


if __name__=='__main__':
    run()
