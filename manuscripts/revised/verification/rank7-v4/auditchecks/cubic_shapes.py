"""Recompute both cubic parameter searches by direct trace evaluation.
Use rational lower bounds for each embedding instead of the printed
integer triangles. Only the final comparisons use the manuscript search.
"""
from cubic_end import K3,ref,determinant,sq
from fractions import Fraction as Q
from itertools import product,combinations,combinations_with_replacement
from functools import cache
from math import isqrt,gcd,lcm,prod
from number import peval
from contextlib import redirect_stdout
from collections import Counter
import io
@cache
def factors(n):
    assert n>0
    h=[]
    a=2
    while a*a<=n:
        if n%a==0:
            e=0
            while n%a==0:n//=a;e+=1
            h.append((a,e))
        a=3 if a==2 else a+2
    if n>1:h.append((n,1))
    return h
@cache
def divisors(n,square=False):
    return sorted(prod(r) for r in product(*[[p**j for j in range(1+e*(1+square))] for p,e in factors(n)]))
def v(n):return (n&-n).bit_length()-1
class Model(K3):
    def __init__(self,c):
        super().__init__(c)
        self.p=3 if c==9 else c
        self.u=self.mul(self.x,self.x)
        self.v=self.mul(self.y,self.y)
        pi=self.add(self.const(2),self.x) if c==9 else self.add(self.one,self.x,self.u)
        self.rays=(self.one,pi,self.mul(pi,pi,self.unitinv(self.v if c==9 else self.u)))
        for j,w in enumerate(self.rays):
            a,b=(j,(-j)%3) if c==9 else ((-j)%3,j)
            assert self.det(w)==self.p**j
            assert self.mul(w,w,w)==self.scale(self.mul(self.power(self.u,a),self.power(self.v,b)),self.p**j)
        # The orientation and the height bound require a rational enclosure.
        l=Q(1);r=Q(4)
        for _ in range(22):
            mid=(l+r)/2
            if peval(self.f,mid)<0:l=mid
            else:r=mid
        assert peval(self.f,l)<0<peval(self.f,r)
        self.l,self.r=l,r
    def unitinv(self,a):
        u=self.mul(self.sig(a),self.sig(self.sig(a)))
        assert self.mul(a,u)==self.one
        return u
    def power(self,x,n,m=0):
        if n<0:return self.power(self.unitinv(x),-n,m)
        if not n:return self.one
        b=self.power(x,n//2,m)
        z=self.mul(b,b,x) if n%2 else self.mul(b,b)
        return tuple(a%m for a in z) if m else z
    def units(self):
        units={self.scale(self.mul(self.power(self.x,j),self.power(self.y,k)),sg)
               for j,k,sg in product(range(-6,7),range(-6,7),(-1,1))}
        # Search a larger box in the power basis, via trace dual diagonal entries.
        H=self.dualgram(self.one,self.c**2)
        ranges=[range(-a,a+1) for a in (isqrt(31*H[i][i])//self.c for i in range(3))]
        small={z for z in product(*ranges) if self.tr(self.mul(z,z))<=31 and abs(self.det(z))==1}
        assert small<=units
        assert self.r+1+(self.l+1)**2/self.l+self.r*(self.r+1)<32
        # For each unramified prime test the two units separately, with exact
        # division by two after reducing the numerator to the right parity.
        for q in {7:[13,61],9:[7],13:[],19:[67]}[self.c]:
            L=[]
            for t in self.u,self.v:
                raw=self.power(t,q**3-1,q**3)
                assert all((x-y)%q==0 for x,y in zip(raw,self.one))
                d=tuple((x-y)//q for x,y in zip(raw,self.one))
                L.append(self.add(self.scale(d,2),self.scale(self.mul(d,d),-q)))
            cols=list(zip(*L))
            assert gcd(q*q,*(determinant([a,b]) for a,b in combinations(cols,2)))==(1 if q==13 else q)
        print('Cubic units',self.c,'trace norm through 31',len(small))
    def bound_box(self,bits):
        # In the distinguished embedding U>=l^2, V>=(1+1/r)^2, pi_j>=1.
        u,v=self.l**2,(1+1/self.r)**2
        assert min(u,v)>1
        def powers(z):
            a=[(1,1)]
            while a[-1][0]<a[-1][1]<<bits:
                n,d=a[-1]
                a.append((n*z.numerator,d*z.denominator))
            return a
        I=powers(u);J=powers(v)
        k=len(J)-1
        for i,(n,d) in enumerate(I[:-1]):
            while n*J[k][0]>=d*J[k][1]<<bits:k-=1
            yield i,k
    def shapes(self,bits,cap=None):
        # Compute G directly as traces of the products (sigma Z-Z)/Z etc.
        # This does not use the three closed polynomial formulas.
        p=self.p
        H=self.one
        for i,k0 in self.bound_box(bits):
            r=H
            for k in range(k0+1):
                for j,w in enumerate(self.rays):
                    if not i and not j:continue
                    Z=self.mul(r,w)
                    A=self.tr(Z)
                    if A>=1<<bits:continue
                    U=self.sig(Z);V=self.sig(U)
                    a=self.add(U,self.scale(Z,-1));b=self.add(V,self.scale(Z,-1))
                    inv=self.mul(U,V)
                    C=p**j
                    B=self.tr(inv)
                    aa=self.mul(a,a);ab=self.mul(a,b)
                    t=self.add(a,b)
                    vals=[self.tr(self.mul(inv,y)) for y in (ab,self.mul(t,t),aa)]
                    assert all(y%C==0 for y in vals)
                    G=tuple(x//C for x in vals)
                    if cap is None or cap*gcd(*G)>A:yield Z,A,B,C,p if j else 1,G
                r=self.mul(r,self.v)
            H=self.mul(H,self.u)
    def companions(self):
        c=self.c;cutoff=10100
        for Z,A,B,C,d,G in self.shapes(16):
            # M/Z < cutoff at all three places iff cutoff Z-M totally positive.
            # Its three elementary symmetric functions are rational polynomials.
            for M in range((A//d+1)*d,1<<16,d):
                if cutoff*A<=3*M:break
                if cutoff**2*B-2*M*cutoff*A+3*M*M<=0:continue
                if cutoff**3*C-cutoff**2*M*B+cutoff*M*M*A-M**3<=0:continue
                N=M**3//C
                if N%(c*c)==0 and N>=4*c*c and c*self.var(Z)<=M*M:yield Z,A,B,C,M,G
    def rational(self,data):
        c=self.c
        nz=nl=0
        out=set()
        for Z,A,B,C,d,G in data:
            g=gcd(*G)
            if g<=A:continue
            nz+=1
            for L in divisors(g):
                if L<=A or (A%d or L%d):continue
                N=L**3//C
                if N<c*c*5 or N%(c*c) or 20*A<3*L or c*self.var(Z)>L**2:continue
                nl+=1
                # All decompositions of (L-A)/L via a pair-sum lookup.
                div=[h for h in divisors(L//d) if h>=4]
                pairs={}
                for a,b in combinations_with_replacement(div,2):
                    pairs.setdefault(L//a+L//b,[]).append((a,b))
                for j,S in pairs.items():
                    for left,right in product(S,pairs.get(L-A-j,[])):
                        if left[-1]<=right[0]:out.add((Z,L,left+right))
        assert (nz,nl,len(out))=={7:(33,35,13),9:(20,14,10),13:(17,7,3),19:(14,5,0)}[c]
        print('rational',c,nz,nl,len(out))
        return out
    def double(self,data,co):
        c=self.c
        hits=0
        out=set()
        for Z,A,B,C,d,G in data:
            # The common denominator b divides g. Select W before F.
            for W,R,S,T,M,J in co:
                gap=M-R
                for b in divisors(gcd(*G)):
                    if b*gap<=A:continue
                    L=M*b
                    a=L-A-b*R
                    if a%d or L%a or L<4*a:continue
                    F=L//a
                    NN=L**3//C
                    MM=M**3//T
                    if NN%(c*c) or NN<5*c*c or NN%MM or not sq(NN*MM*F):continue
                    if c*(self.var(Z)+b*b*self.var(W))>L*L:continue
                    hits+=1
                    if all((g+b*j)%L==0 for g,j in zip(G,J)):
                        out.add((Z,L,W,M,F))
        assert (len(data),hits,len(out))=={7:(377,24,4),9:(220,2,0),13:(157,0,0)}[c]
        print('double',c,len(data),hits,len(out))
        return out

def positive():
    recovered=set()
    for c in 7,9,13,19:
        K=Model(c)
        K.units()
        co=set(K.companions()) if c!=19 else set()
        cap=max((z[4] for z in co),default=1)
        q=sorted({p for W,A,B,C,M,G in co for p,e in factors(gcd(M,A,B)) if p!=K.p and p%3==1})
        if co:print('companions',c,len(co),cap,q)
        data=set(K.shapes(360,cap))
        r=K.rational(data)
        t=K.double(data,co) if co else set()
        for Z,L,fs in r:
            if fs.count(4)>=3:continue
            if c==7:
                if L==364:
                    assert all(f%13 for f in fs)
                    continue
                if L==567:
                    a=K.sig(Z);b=K.sig(a)
                    assert {K.tr(K.mul(K.inv(Z),v,v))/L for v in
                            (K.add(y,K.scale(Z,-1)) for y in (a,b))}=={3276026,1359215}
                    continue
                if fs==(4,4,7,56):
                    assert not sq(L**3*prod(fs)//K.det(Z))
                    continue
            recovered.add((c,Z,L,fs,()))
        recovered.update((c,Z,L,(F,),(W,M)) for Z,L,W,M,F in t)
        print('Cross-comparing every retained tuple at',c,flush=True)
        R=ref.cu.Field(c)
        with redirect_stdout(io.StringIO()):
            if co:
                claimed,_=ref.cu.companions(R)
                assert co==set(claimed)
            base=list(ref.cu.shapes(R,360,cap))
            assert data==set(base)
            assert r=={y for y in ref.cu.rational(c,base) if min(y[2])>=4}
            if co:assert t==set(ref.cu.double(c,base,claimed))
    assert recovered==set(ref.spectra())
    print('Matched 17 + 4 input spectra of the row reconstruction.')
if __name__=='__main__':positive()
