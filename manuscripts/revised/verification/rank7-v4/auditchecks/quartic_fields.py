"""§10.4–§10.5. Generate the fields from fundamental discriminants.
Check the cyclic relative generators by a short-vector argument and
a norm obstruction on the quadratic trace, without auxiliary primes.
Input from the paper consists of the displayed radicals and 55 units.
"""
import sys
from pathlib import Path
from math import isqrt, gcd, prod
from functools import cache
from collections import Counter

ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'baseline'/'arithmetic_certificate'))
import quartic_r23_fields as original
if not __debug__:raise SystemExit('Enable assertions')

@cache
def factor(n):
    L=[]
    p=2
    while p*p<=n:
        if not n%p:
            m=0
            while not n%p:
                m+=1
                n//=p
            L.append((p,m))
        p+=1
    if n>1:L.append((n,1))
    return tuple(L)
def sf(n):return all(e==1 for p,e in factor(n))
def core(n):return prod(p for p,e in factor(n) if e%2)
def disc(n):
    k=core(n)
    return k if k%4==1 else 4*k
def candidates():
    fund=[d for d in range(5,625) if disc(d)==d]
    for a in fund:
        for b in fund:
            if a<b<disc(a*b):
                yield a,b,disc(a*b)
        k=core(a)
        if any(p%4==3 for p,e in factor(k)):continue
        # For an odd quadratic conductor the parity fixes the character
        # at two (none, conductor 4, or one of the two at conductor 8).
        for b in range(a,625,a):
            n=b//a
            if n%16==0:continue
            e=(n&-n).bit_length()-1
            u=n>>e
            if gcd(k,u)>1 or not sf(u):continue
            if k%2==0:
                if e==1:yield a,b,b
            elif e==3 or e==(0 if (k%8==1)==(u%4==1) else 2):
                yield a,b,b
# Use a narrower directed rounding than the published one. Every necessary
# field must occur in this test AND be present in the published enumeration.
B=10**10
@cache
def ub(d,x=1):return isqrt(B*B*x//d)+1
def descent(ds):
    a,b,c=ds
    if a<=12:return True
    cm=2 if b==c else 1
    p,q,r=[ub(d,gcd(d,2)) for d in ds]
    h1=q+r
    h2=p+max(ub(d,cm*gcd(d,2)) for d in [b,c])
    low=[15000000 if d==24 else max(0,(2*B//5-ub(d,m*gcd(4,d)))//4)
         for d,m in zip(ds,(1,cm,cm))]
    assert B*3==2000*15000000
    u,v=min(low),max(low)
    return (h1*h2)**2*a>=b*c*(4*u*(2*v-u))**2
def positive(ds):
    a,b,c=ds
    if a<=12:return True
    N=4*prod(ds)
    D=isqrt(isqrt(N))
    C=[ub(d,2 if b==c and i else 1) for i,d in enumerate(ds)]
    for j in range(9):
        up=(B+D-1)//D
        u,v,w=sorted(max((2*B//5-t)//4,(2*B//5-t)//2-up) for t in C)
        assert u>0
        D=max(D,isqrt(N*v*w)//B,N*u*v*max(w,2*B//5-up-u-v)//B**3)
    if 2*B//5>sum(ub(d) for d in ds)+(4*B+D-1)//D:return False
    def H(d,quartic):
        if d%2==0:return ub(d,16)
        if quartic:return ub(d,17 if a%8==5 else 25)
        return ub(d,9 if d%8==5 else 25)
    up=(20*B+D-1)//D
    return 213*B//100<=up+ub(D,96)+sum(H(d,i and b==c) for i,d in enumerate(ds))
def fields():
    raw=list(candidates())
    assert len(set(raw))==len(raw)
    keep={ds for ds in raw if descent(ds) or positive(ds)}
    assert (40,80,80) in keep and not positive((40,80,80))
    keep.remove((40,80,80))
    given=set(original.fields())
    assert keep<=given,(len(keep-given),list(keep-given)[:10])
    print('Raw conductor triples',len(raw),'after directed bounds and 40,80,80',
          len(keep),'other triples in the supplied list',sorted(given-keep))
    return sorted(given)
@cache
def pell(d):
    # Convergents of (sqrt(d)-q)/2. The convergent numerator is the
    # coefficient of 1 in the basis (1,(q+sqrt(d))/2).
    q=d%2
    a,m=-q,2
    r,u,s,v=1,0,0,1
    while True:
        h=(isqrt(d)+a)//m
        r,u,s,v=h*r+u,r,h*s+v,s
        x=2*r+q*s
        if x*x-d*s*s==4:return x,s
        a=h*m-a
        m,j=divmod(d-a*a,m)
        assert not j and m>0

def quadratic(d,p,t):
    # Tuples are trace of unit, sign of radical, twice B, norm of B.
    X,Y=pell(d)
    x,y=2,0
    while x<=p+1:
        assert x*x-d*y*y==4
        m=gcd(d,x+2)
        # Remove repeated factors, including powers of 2 common to d.
        m=prod(q for q,e in factor(m) if exponent(x+2,q)%2)
        z=isqrt((x+2)//m)
        assert m*z*z==x+2 and not y%z,(m,z,x,y,d,pell(d))
        u,v=m*z,y//z
        assert u*u-d*v*v==4*m
        yield x,1,u,v,m
        if y and x<=t+1:yield x,-1,u,-v,m
        x,y=(X*x+d*Y*y)//2,(x*Y+y*X)//2
def exponent(n,q):
    assert n
    e=0
    while n%q==0:e+=1;n//=q
    return e
# Integral basis generation is unnecessary. Work in the radical basis
# 1,sqrt(d),Y,Z (common denominator 16 only when evaluating integral elements).
class Model:
    def __init__(self,ds):
        self.ds=ds
        d,c,f=ds
        self.d=d
        self.cyc=c==f
        if self.cyc:
            h,j={5:(1,2),8:(2,2),13:(3,2),17:(4,1),41:(4,5)}[d]
            n=c//d//(2 if d==8 else 4 if c%2==0 else 1)
            b=n*{5:10,8:8,13:26,17:17,41:41}[d]
            assert h*h+j*j==d
            self.h,self.j,self.b=h,j,b
            self.diag=(1,d,b,b)
            self.Y2=(b,b*h//d)
        else:
            self.z=isqrt(d*c*f)
            assert self.z**2==d*c*f
            self.diag=(1,d,c,f)
        # Multiplier maps for each pair of nonconstant basis vectors.
        if self.cyc:
            self.table=((0,0,h,j),(0,0,j,-h),(0,b*j//d,0,0))
        else:
            self.table=((0,0,0,self.z//f),(0,0,self.z//c,0),(0,self.z//d,0,0))
    def mul(self,x,y):
        a,b,c,d=x
        u,v,w,z=y
        h=a*v+u*b
        j=a*w+u*c
        l=a*z+u*d
        e=b*w+c*v
        f=b*z+d*v
        g=c*z+d*w
        t,m,n=self.table
        if self.cyc:h+=(c*w-d*z)*self.Y2[1]
        return (a*u+self.d*b*v+self.diag[2]*c*w+self.diag[3]*d*z,
                h+g*n[1],j+e*t[2]+f*m[2]+g*n[2],l+e*t[3]+f*m[3])
    def move(self,x):
        a,b,c,d=x
        return (a,-b,-d,c) if self.cyc else (a,-b,c,-d)
    def orbit(self,x):
        a,b,c,d=x
        y=self.move(x)
        return (x,(a,b,-c,-d),y,conj(y))
def conj(x):return x[0],x[1],-x[2],-x[3]
def div(x,m):
    assert all(y%m==0 for y in x)
    return tuple(y//m for y in x)
def floorQ(x,y,d,z=1):
    return (x+(isqrt(d*y*y) if y>=0 else -1-isqrt(d*y*y)))//z
def signQ(x,y,d):
    if x==y==0:return 0
    return 1 if floorQ(x,y,d)>=0 else -1
def signR(K,t):
    # For a totally positive relative unit the sign of R-1 is the
    # sign of R-jR. Multiply the moving part by positive Y.
    a,b,c,d=t
    return signQ(K.d*c,K.h*c+K.j*d,K.d)
def cat(K):
    # Use tabulated coefficients as data, verify them by direct operations.
    a,c,_=K.ds
    w=original.WITNESS[c] if a in (5,8) else original.EXTRA[a,c]
    x,y,i,j=w
    assert K.mul(w,conj(w))==(16,0,0,0) and signR(K,w)==1
    assert x*x>a*y*y and x>0 and y>0
    # R satisfies X^4-x X^3+(2+(x²-d y²)/4)X²-x X+1.
    assert (x*x-a*y*y)%4==0
    return tuple(4*q for q in w)
def short(K):
    d,c,_=K.ds
    U=cat(K)
    # If the index in the square lattice is even it has norm factor two.
    # For positive square V²=U sigma U use the two necessary tests.
    T=div(K.mul(U,K.move(U)),16)
    a,b=T[:2]
    assert not a%4 and not b%4
    tr=a//4+4
    K4=tr*tr-d*(b//4)**2
    assert K4>0 and not K4%4
    h=isqrt(K4//4)
    assert 4*h*h!=K4 or isqrt(tr+2*h)**2!=tr+2*h
    # Proper odd index >= 5. A shortest generator R then has both
    # |log_2| at most sqrt((p^2+q^2)/5), with p,q the bit lengths below.
    x,y=U[:2]
    p=floorQ(x,y,d,8).bit_length()
    q=floorQ(x,-y,d,8).bit_length()
    k=1+isqrt(((p*p+q*q)*1024-1)//5)
    t=2**k
    for i in range(5):t=isqrt(t)
    cap=t+2
    # If T=R+1/R has rational trace down to K^<j> (i.e. T in Q),
    # R would be quadratic, hence fixed by j. Otherwise T=(A+B sqrt d)/2.
    n=r=0
    for B0 in range(1,2*cap//isqrt(d)+1):
        rad=isqrt(d*B0*B0)
        lo=5+rad
        hi=2*cap-rad-1
        for A in range(lo+(lo-d*B0)%2,hi+1,2):
            n+=1
            H=A*A+d*B0*B0-16
            J=2*A*B0
            # T²-4 = (R-1/R)^2 is a square times Y². Its rational norm
            # is d times a square. Then (T²-4)/Y² is itself a square in F.
            m=H*H-d*J*J
            assert m>0
            if isqrt(d*m)**2!=d*m:continue
            r+=1
            g,h=K.Y2
            a=H*g-d*h*J
            b=J*g-h*H
            den=4*(g*g-d*h*h)
            Z=a*a-d*b*b
            u=isqrt(Z)
            if u*u!=Z:continue
            # If (a+b sqrt d)/den is a square then 2(a +/- u)/den
            # is a rational square for one choice of sign.
            if not b:
                for v in (a,d*a):
                    assert isqrt(v*den)**2!=v*den,(K.ds,A,B0)
            else:
                for v in (a-u,a+u):
                    assert v>0 and isqrt(2*v*den)**2!=2*v*den,(K.ds,A,B0)
    return cap,n,r
def check():
    cases=fields()
    counts=Counter()
    for ds in cases:
        K=Model(ds)
        for d in ds[:1 if K.cyc else 3]:
            uu=list(quadratic(d,10**99,10**6))
            assert len(uu)==len(set(uu))
            assert {(m,a,b,x) for x,k,a,b,m in uu}==set(original.quadratic_rays(d,10**99,10**6))
        if K.cyc:
            cap,n,r=short(K)
            counts['fields']+=1
            counts['traces']+=n
            counts['possible norm']+=r
            counts['maximum cap']=max(cap,counts['maximum cap'])
    print('Pell coordinates agree for all 559 fields. Relative generators',dict(counts))
if __name__=='__main__':check()
