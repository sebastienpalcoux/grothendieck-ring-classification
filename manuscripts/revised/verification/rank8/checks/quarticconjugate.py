"""A four and conjugate characters having the same rational codegree."""
from collections import Counter, defaultdict
from itertools import product
from math import isqrt
from quarticfour import (F, high, prices, bound, split, ds, cyclic, factors,
                         ordp, oddpart, indicators, single9)
from quartic_field import Field, integral_basis


def fundamental(d):
    if not d or d==1:return False
    if d%4==0 and (d//4)%4 in (2,3):
        d//=4
    elif d%4!=1:
        return False
    return all(t==1 for t in factors(abs(d)).values())


def discriminants(f):
    for d in range(-f,f+1):
        if not fundamental(d) or 2*f%d:continue
        if d<0 and (f%d or isqrt(f//-d)**2!=f//-d):continue
        yield d


def allowed(f,d,h,p):
    s=F(3,4)-F(2,f)-F(1,h)
    if s>bound(p,2):return False
    if f==8 and (not split(p) or s>bound(p,1)):return False
    a,b,c=ds(p)
    k=cyclic(p)
    r=abs(d)*h
    if k%oddpart(r):return False
    if ordp(r*a*b*c)%2:
        if any(z%2 for z in (a,b,c)):return False
        if b!=c and (not f%8 or not h%8):return False
    for l in factors(f*h):
        if l==2:continue
        n=max(ordp(f,l),ordp(h,l))
        if ordp(s.denominator,l)!=n:return False
        u=ordp(k*r,l)
        if u%2 or pow(k*r//l**u,(l-1)//2,l)!=1:return False
        if 1 in (ordp(f,l),ordp(h,l)) and n!=1:return False
        if ordp(f,l)==1 and a*b*c%l:return False
        if n==1 and not d%l and not h%l:
            if not any(pow(a1,(l-1)//2,l)==1 for a1 in
                       ((a,b,c) if b!=c else (a,))):return False
    valid=False
    for i,j in product(indicators(f,2),indicators(h,1)):
        q=1-F(i,f)-F(j,h)
        if q<2*s-F(1,2):continue
        rr=max(s+(q-1)/2,5*s-2*q-1)
        if f*h%3:rr=max(rr,s)
        if f%3 and h==9:
            if 2*s+q>single9(p):continue
            rr=max(rr,s-F(1,18))
        if prices(p,s,q,rr):
            if (f,d,h)==(12,8,10):
                assert ds(p)==(5,15,15) and 5*i+6*j!=16
            valid=True
    return valid


def lists():
    s=F(3,4)-F(3,13)
    assert not any(prices(p,s,1-F(3,13),s) for p in high())
    assert all(bound(p,1)<F(41,100) for p in high() if split(p))
    out=defaultdict(set)
    for f in range(8,52):
        for d in discriminants(f):
            m=F(2059,10000)-F(2,f)
            for h in range(6,12 if f==8 else int(1/m)+1):
                if h==7:continue
                for p in high():
                    if allowed(f,d,h,p):out[f,d,h].add(ds(p))
    return out


def biquadratic(D):
    K=Field(D)
    B=list(zip(*integral_basis(D)))
    counts=Counter()
    for v in product(range(16),repeat=4):
        if not any(z%2 for z in v):continue
        w=tuple(sum(a*b for a,b in zip(v,row)) for row in B)
        # The coordinates have denominator 16, so Tr(w)=w[0]/4.
        if w[0]%32:continue
        n=K.elementary(w)[-1]//(16**4)
        if n%16==0:continue
        r=(n&-n).bit_length()-1
        if r%2 or (r and w[0]%64):continue
        counts[r]+=1
        z=K.adjugate(w)
        assert any((K.mul(u,z)[0]-16*n)%(64<<r) for u in K.orbit(w)[1:])
    return counts[0],counts[2]


# X^4 in the power basis, generators above 5 and the other ramified
# prime, four units, and residue maps verifying their independence.
data={
 15: ((-1,-4,4,1),(1,1,0,0),(-1,1,1,0),
      ((-1,0,0,0),(-1,3,0,-1),(-1,1,0,0),(-1,-3,1,1)),
      ((29,4),(29,14),(31,3),(31,6))),
 20: ((-5,0,5,0),(0,1,0,0),(2,-3,-1,1),
      ((-1,0,0,0),(2,0,-1,0),(2,1,-1,0),(3,3,-1,-1)),
      ((19,6),(19,11),(19,13),(79,43)))}


def cyclic_trace(d):
    coeff,A,B,U,R=data[d]
    one=(1,0,0,0)
    def mul(a,b):
        T=[0]*7
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                T[i+j]+=x*y
        for i in range(6,3,-1):
            for j,z in enumerate(coeff):T[i+j-4]+=T[i]*z
        return tuple(T[:4])

    def pr(z):
        w=one
        for c in z:w=mul(w,c)
        return w

    def evaluate(y,x):
        return sum(t*x**j for j,t in enumerate(y))

    def matrix(y):
        return [mul(y,a) for a in basis]

    def det(M):
        if not M:return 1
        return sum((-1)**i*u*det([row[:i]+row[i+1:] for row in M[1:]])
                   for i,u in enumerate(M[0]) if u)

    def norm(y):return det(matrix(y))

    def trace(y):return sum(u[i] for i,u in enumerate(matrix(y)))

    basis=[tuple(int(i==j) for i in range(4)) for j in range(4)]
    assert all(norm(u)==1 for u in U)
    assert (norm(A),norm(B))=={15:(-5,-9),20:(5,-4)}[d]
    assert all((x**4-evaluate(coeff,x))%p==0 for p,x in R)
    units=[pr([u for u,z in zip(U,v) if z]) for v in product(range(2),repeat=4)]
    assert len({tuple(pow(evaluate(u,x),(p-1)//2,p) for p,x in R)
                for u in units})==16
    # Bracket all four roots in intervals of length 1/100.
    def poly(x):return x**4-evaluate(coeff,x)
    roots=[(F(t,100),F(t+1,100)) for t in range(-200,200)
           if poly(F(t,100))*poly(F(t+1,100))<0]
    assert len(roots)==4

    def positive(y):
        # Refine each root bracket until polynomial interval evaluation
        # determines the sign of y there.
        for l,h in roots:
            for _ in range(30):
                a=b=0
                for c in reversed(y):
                    t=(l*a,h*a,l*b,h*b)
                    a=min(t)+c
                    b=max(t)+c
                if a>0:break
                if b<0:return False
                m=(l+h)/2
                if poly(m)*poly(l)<0:h=m
                else:l=m
            else:raise AssertionError(y)
        return True
    Y=[mul(v,v) for v in product(range(4),repeat=4) if norm(v)%2]
    count=0
    for i,j in product((1,3),(0,1)):
        for u in units:
            w=pr([A]*i+[B]*j+[u])
            if not positive(w):continue
            count+=1
            assert (j==1)==(d==15)
            assert all(trace(mul(w,z))%8 for z in Y)
    return count,len(Y)


def run():
    out=lists()
    print("Four and a conjugate pair, (f, discriminant, h), field counts",
          sorted((k,len(v)) for k,v in out.items()))
    assert set(out)=={(8,-8,8),(8,8,8),(12,8,8),(12,8,10),
                      (16,-4,8),(16,8,8)}|{(10,5,h) for h in (9,16,36,144)}
    assert out[16,-4,8]=={(8,16,16)}
    assert out[16,8,8]=={(5,8,40),(8,12,24),(8,16,16),(5,15,15),(5,20,20)}
    print("  biquadratic residues by valuation",
          [biquadratic(d) for d in ((5,8,40),(8,12,24))])
    print("  cyclic positive representatives and unit residues",
          [cyclic_trace(d) for d in (15,20)])


if __name__=="__main__":run()
