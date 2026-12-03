"""Certify a finite interval of formal-codegree heights. All bounds are rational."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import floor, ceil, isqrt
from argparse import ArgumentParser
from sympy import Matrix, Poly, symbols

DATA = {
 4: ([1,4,-4,-1,1],[-2,0,1],[[0,-3,0,1],[-3,0,1],[-1,1]],F(3,5)),
 6: ([-1,-2,7,2,-7,-1,1],[-2,-18,7,28,2,-4],[[5,19,-13,-29,-1,4],[4,12,-9,-21,-1,3],[4,10,-10,-15,0,2],[13,41,-32,-65,-2,9],[0,9,-3,-14,-1,2]],F(1))}
Q=10**9

def logsmall(x):
    assert 1<=x<=2
    t=(x-1)/(x+1)
    # The tail is bounded uniformly since |t| <= 1/3.
    y=2*sum(t**(2*i+1)/(2*i+1) for i in range(15))
    return y,y+F(9,4*31*3**31)

@lru_cache(None)
def logbound(x):
    x=F(x); k=0
    while x>2: x/=2; k+=1
    while x<1: x*=2; k-=1
    L,H=logsmall(x); l,h=logsmall(F(2))
    return floor(Q*(L+min(k*l,k*h))),ceil(Q*(H+max(k*l,k*h)))

def interval_polynomial(c,I):
    l=h=0
    for a in reversed(c):
        vals=[l*t for t in I]+[h*t for t in I]; l=min(vals)+a; h=max(vals)+a
    return l,h

def arithmetic(poly):
    r=len(poly)-1; zero=(0,)*r; one=(1,)+zero[1:]
    def pad(x):return tuple(x)+zero[len(x):]
    def mul(x,y):
        z=[0]*(2*r-1)
        for i,a in enumerate(x):
            if a:
                for j,b in enumerate(y):z[i+j]+=a*b
        for i in range(len(z)-1,r-1,-1):
            for j in range(r): z[i-r+j]-=z[i]*poly[j]
        return tuple(z[:r])
    def ev(c,x):
        z=zero
        for t in reversed(c):z=mul(z,x); z=(z[0]+t,)+z[1:]
        return z
    def invunit(u):
        M=Matrix.hstack(*(Matrix(mul(u,tuple(int(i==j) for j in range(r)))) for i in range(r)))
        assert abs(M.det())==1
        return tuple(map(int,M.inv()[:,0]))
    def power(u,n):
        z=one
        while n:
            if n%2:z=mul(z,u)
            n//=2
            if n:u=mul(u,u)
        return z
    return one,pad,mul,ev,invunit,power

def sweep(r,limit):
    poly,sg,units,s=DATA[r]; d=r-1
    one,pad,mul,ev,invunit,power=arithmetic(poly)
    g=lambda u: ev(u,pad(sg))
    unit=list(map(pad,units)); neg=[invunit(u) for u in unit]
    images=[]; a=pad((0,1)); y=a
    for _ in range(r):images.append(y); y=g(y)
    assert y==a and len(set(images))==r and all(x%2==0 for x in (g(a)[i]-mul(a,a)[i] for i in range(r)))
    X=symbols('X'); pp=Poly(sum(c*X**i for i,c in enumerate(poly)),X)
    (l,h),_=pp.intervals(eps=F(1,10**30))[0]; I=tuple(F(int(t.p),int(t.q)) for t in (l,h))
    rows=[]; sig=[]
    E=2**55
    for a in images:
        row=[]; signs=[]
        for u in unit:
            l,h=interval_polynomial(ev(u,a),I);assert l*h>0
            signs.append(int(h<0)); l,h=sorted((abs(l),abs(h)))
            lo,_=logbound(F(floor(l*E),E)); _,hi=logbound(F(ceil(h*E),E)); assert hi-lo<=2
            row.append((hi+lo)//2)
        rows.append(row);sig.append(signs)
    # A common sign is absorbed in the torsion generator -1.
    signatures=[z for z in product(range(2),repeat=d) if len({sum(v*w for v,w in zip(z,row))%2 for row in sig})==1]
    M=Matrix(rows[:d])/Q; J=M.inv(); hn=max(sum(abs(t) for t in J.row(i)) for i in range(d))
    B=Matrix(d,r,lambda i,j:int(i==j)-int(i+1==j)); H=J*B
    P=logbound(F(10))[1]*limit; L=logbound(F(12))[1]; slab=Q
    exponent_bound=ceil(2*hn*(P+L)/Q); err=F(2*d*exponent_bound,Q)*hn
    assert 2*d*hn<Q/2 and err<F(1,10)
    # Deliberately loose common window on every non-Perron conjugate.
    lo=logbound(F(2) if r==4 else F(3,2))[0]; hi=logbound(F(12))[1]
    bounds=[]
    for i in range(d):
        values=[(H[i,j]*lo/Q,H[i,j]*hi/Q) for j in range(1,r)]
        bounds.append((sum(min(v) for v in values)-err,sum(max(v) for v in values)+err))
    @lru_cache(None)
    def up(j,n):return power((unit if n>=0 else neg)[j],abs(n))
    total=integral=moment=0; hits=[]; seen=set()
    for k in range(0,P//slab+1):
        low=k*slab; high=min(P,(k+1)*slab)
        boxes=[]
        for j,(l,h) in enumerate(bounds):
            v=(H[j,0]*low/Q,H[j,0]*high/Q);boxes.append((ceil(l+min(v)),floor(h+max(v))))
        for parity in signatures:
            grids=[range(l+(p-l)%2,h+1,2) for (l,h),p in zip(boxes,parity)]
            for z in product(*grids):
                width=2*sum(map(abs,z)); lower=low; upper=high; part=0
                for i,row in enumerate(rows[:d],1):
                    part+=sum(x*y for x,y in zip(row,z));lower=max(lower,lo+part-i*width);upper=min(upper,hi+part+i*width)
                    if lower>upper:break
                if lower>upper or z in seen:continue
                seen.add(z); total+=1
                v=one
                for j,n in enumerate(z):v=mul(v,up(j,n))
                if sum(j*k for j,k in zip(z,sig[0]))%2:v=tuple(-c for c in v)
                v0=v; parts=[one]
                for j in range(d):parts.append(mul(parts[-1],v));v=g(v)
                assert mul(parts[-1],v)==one
                b=tuple(map(sum,zip(*parts)))
                if any(c*s.denominator%s.numerator for c in b):continue
                integral+=1
                # g^i(u^-1)= product of the other r-1 conjugates. For i=0
                # an inverse comes from the cyclic partial product.
                vi=g(parts[-1]);assert mul(vi,v0)==one
                cc=[0]*r
                for p in parts:
                    for j,t in enumerate(mul(p,vi)):cc[j]+=t
                    vi=g(vi)
                idx=next(j for j,c in enumerate(b) if c)
                assert all(x*b[idx]==cc[idx]*y for x,y in zip(cc,b))
                tau=1-s+s*F(cc[idx],b[idx]);
                if tau.denominator!=1:continue
                moment+=1
                D=tuple(c*s.denominator//s.numerator for c in b)
                hits.append((z,D,int(tau)))
    print(r,'signature masks',len(signatures),'logarithmic candidates',total,'integral',integral,'integral inverse moment',moment,flush=True)
    for exponents,D,tau in hits:
        upper_dimension=ceil(interval_polynomial(D,I)[1]); assert upper_dimension<=10**6,(r,exponents,upper_dimension)
        print('surviving exponents',exponents,'ceiling of dimension',upper_dimension,'inverse moment',tau,flush=True)
    return hits

if __name__=='__main__':
    p=ArgumentParser();p.add_argument('--limit',type=int,default=1000);p.add_argument('--rank',type=int,nargs='*',default=[4,6]);args=p.parse_args()
    for r in args.rank:sweep(r,args.limit)
