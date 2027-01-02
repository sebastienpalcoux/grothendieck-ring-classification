"""Outer conductor bound for the cubics and scalar endpoint inequalities."""
from cubic_shapes import factors,divisors,v,gcd,Q,isqrt,lcm,prod
from itertools import combinations_with_replacement as cwr
from collections import Counter
def conductors():
    return [c for c in range(31,178)
            if all((p==3 and n==2) or (p%3==1 and n==1) for p,n in factors(c))]
def rational():
    # Use a strict rational majorant of each radical, by scaled integer sqrt.
    def ceilroot(a,b=1):
        return Q(isqrt(a*10**24//b)+1,10**12)
    assert 3**1024>2**828*1024**24 and 1025**24<3*1024**24
    assert 9*19*67**4*2**27<2**59 and 9*7*61**4*13**4*18571<2**59
    assert 9*13*7**4*12168<2**59
    assert 2*(Q(9,10100)+3*ceilroot(6,10100))+2*ceilroot(6,7)<2
    assert 2*ceilroot(3,7)+Q(9,1600000)+3*ceilroot(6,1600000)<Q(1316,1000)
    s=Q(496,1000)
    assert 500**3*s/3>4500**2
    assert 500**3*s/3*(2*(s-ceilroot(1,7))/3-Q(1,4500))>1600000
    for f in (4,5):
        x,y=Q(1,4),Q(1,f)
        t=x+y
        r=t+Q(1,250)
        u=x*x+y*y
        M=lambda z:6*z-3*z*z-9*u
        assert 36*r*(r-3*u)<6*M(t)**2
        assert 3-6*r+6*r*r/M(r)>Q(1316,1000)
    r=Q(5,12)+Q(1,250)
    a=Q(1006,1000)
    assert a<6*(a-Q(5,4)*r)**2
    assert 3-6*r+r/(a-Q(5,4)*r)>Q(135,100)
    assert (Q(6,7)-ceilroot(5,7))*190>6*ceilroot(1,7)
    assert (Q(6,7)-ceilroot(5,9))*19>6*ceilroot(1,9)
    # Rational chamber for (4,4,8) and (4,5,5) in conductor 31.
    for fs in ((4,4,8,31),(4,5,5,31)):
        u=1-sum(Q(1,f) for f in fs)
        assert u>Q(317,1000)
    r=Q(317,1000)
    assert 3*(r*r+3*(Q(1,4)**2+2*Q(1,5)**2))-1-r>Q(1,4)
    d=248**3*(r*r-Q(1,31))/9
    assert 2*ceilroot(1,31)+3/d+3*ceilroot(6*d.denominator,d.numerator)<Q(2,5)
    assert Q(3,5)-ceilroot(7,248)>Q(2,5)
    assert Q(1,3)-Q(1,4)-Q(2,25)<Q(6,100)**2
def hoshitest():
    for c,ts in ((7,[-1,5,12,1259]),(9,[0,3,54]),(13,[1,66]),(19,[2,2389])):
        ps=set()
        for t in ts:
            n=t*t+3*t+9
            ps.update(p for p,_ in factors(n) if p!=3 and c%p)
        print('Unramified primes other than three',c,sorted(ps))
        assert ps=={7:{61},9:{7},13:set(),19:{67}}[c]
def inert(c):
    # Generate sorted quartets directly with an lcm upper bound. At each
    # position (except the last), use the mass at the current smallest
    # allowed denominator for every remaining slot. Neither the dyadic
    # parity nor the odd-mass equality is imposed until the final test.
    U,a=(6000,Q(57,100)) if c==37 else (1200,Q(111,250))
    assert c*a*a>=12 and Q(2,3)-a>Q(9,U) and (Q(2,3)-a-Q(9,U))**2*U>54
    K=max(n for n in range(1,910) if n**3<20*U**2)
    assert (K+1)**3>=20*U**2
    ct=Counter()
    for x,y,z in cwr(range(4,16),3):
        t=1-Q(1,x)-Q(1,y)-Q(1,z)
        if t<=Q(3,20) or c*(t-Q(1,z))**2>4:continue
        for f in range(z,K+1):
            s=t-Q(1,f)
            if s<Q(3,20):continue
            if c*s*s>4:break
            ell=lcm(x,y,z,f)
            n=lcm(ell**3,c**2)
            if n*s>=3*U*U:continue
            ct['size']+=1
            fs=x,y,z,f
            if ell%2==0 and sum(v(g)==v(ell) for g in fs)%2==0:continue
            ct['parity']+=1
            L=s*s+3*sum(Q(1,g*g) for g in fs)
            if ell%2 and 2*s<3*L-1:continue
            ct['odd']+=1
            d=max(isqrt(int(n*s/3)),int(n*(s*s-Q(1,c))/9))
            r=3*L+s-1-a-Q(9,d)
            assert r>0 and r*r*d>54,(c,fs,d)
    return ct
def split(c):
    # For v2>=4 the least possible F has valuation 4: z<=14.
    # Retain only a witness to the existence of each valuation type.
    out={}
    for x,y,z in cwr(range(4,15),3):
        B=prod(p for p,_ in factors(c) if (x*y*z)%p)
        for j in range(5):
            f=next(k for k in range(z,z+2*B*2**j) if k%B==0 and v(k)==j)
            t=list(map(v,[x,y,z,f]))
            if max(t) and t.count(max(t))%2==0:continue
            if c*(1-sum(Q(1,h) for h in (x,y,z,f)))**2>4:continue
            out.setdefault((x,y,z),[]).append((j,f))
    expected={(4,4,4)} if c in (31,43,61,63,67) else set()
    if c==31:expected|={(4,4,5),(4,4,6),(4,4,7),(4,4,8),(4,5,5),(4,5,6)}
    if c==43:expected.add((4,4,5))
    if c==63:expected.add((4,5,6))
    assert set(out)==expected
    for b,L in out.items():
        if b==(4,5,6):assert all(j==0 for j,f in L)
        if b==(4,4,6):assert all(j>1 for j,f in L)
        if b==(4,4,8):assert L==[(0,31),(1,62)] and 31*(Q(3,8)-Q(1,93))**2>4
    return out
def main():
    rational()
    hoshitest()
    C=conductors()
    print('Outer conductors',C)
    assert len(C)==20 and C[:3]==[31,37,43]
    assert 31*(Q(1,2)-Q(2,15))**2>4
    for c in C:
        if c in (31,43):
            assert pow(2,(c-1)//3,c)==1
            assert all(pow(x,(c-1)//3,c)!=1 for x in (5,7))
        else:print('Inert',c,dict(inert(c)))
        if c!=37:
            a=split(c)
            if a:print('Split',c,a)
if __name__=='__main__':main()
