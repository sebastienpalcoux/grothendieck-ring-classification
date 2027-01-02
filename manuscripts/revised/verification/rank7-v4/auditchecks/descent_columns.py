"""Re-enumerate the induction columns in a quadratic integral basis.
Use variables Tr(beta) and Tr(beta/P), then compute all monomial traces
in Z[omega]. Test the actual columns V and W V^sigma simultaneously.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from descent_spectra import *
class OK:
    def __init__(self,f):
        self.c=f.c
        self.q=self.c%2
        self.d=(self.c-self.q)//4
        self.T,self.B,self.C,_=tables(self.c,f.T[1],f.b)
    def make(self,a,b):
        assert not (a-self.q*b)%2
        return ((a-self.q*b)//2,b)
    def tr(self,z):return 2*z[0]+self.q*z[1]
    def inv(self,z):return (z[0]+self.q*z[1],-z[1]) # conjugation
    def mul(self,z,w):
        a,b=z
        r,t=w
        return (a*r+self.d*b*t,a*t+b*r+self.q*b*t)
    def scale(self,z,r,v):
        assert not (z[0]*r)%v and not (z[1]*r)%v
        return (z[0]*r//v,z[1]*r//v)
    @cache
    def prim(self,i):
        y=root(self.B[i]*(self.T[i]-2)//self.c)
        return self.make(self.B[i]*self.C[i],y)
    @cache
    def W(self,i):return self.scale(self.mul(self.prim(i),self.prim(i)),1,self.B[i])
    @cache
    def pow(self,z,n):
        return (1,0) if not n else self.mul(self.pow(z,n-1),z)
    @cache
    def division(self,i,x):
        # beta=(p+y sqrt(c))/2. p < x Tr(P) by positivity.
        c=self.c
        z=self.prim(i)
        vals=[]
        for p in range(1,x*self.tr(z)):
            if not i:
                if p!=x:continue
                cap=isqrt((p*p-1)//c)
                Y=range(-cap,cap+1)
            else:
                y,h=divmod(self.B[i]*(self.C[i]*p-2*x),c*z[1])
                if h:continue
                Y=(y,)
            for y in Y:
                if c*y*y>=p*p or (p-y*self.q)%2:continue
                v=self.make(p,y)
                assert self.tr(self.mul(v,self.inv(z)))==x*self.B[i]
                vals.append(v)
        return vals
    def raw(self,data,P,S,sg):
        n,e,q,k=data
        A=self.scale(self.mul(self.prim(e),self.inv(self.prim(n))),q,self.B[n])
        head=((e,1,A),) if sg else ()
        init=k-q*self.C[n] if sg else k
        # The two static eights at (c,k)=(8,1224) must be allowed
        # to carry conjugate assignments as well as two integer values.
        for g,m in Counter(S).items():
            if m>=2 and g>=self.c and 2*g%self.c==0:
                assert (self.c,k,g,m,sg)==(8,1224,8,2,True)
                yield from self.raw(data,P+((0,k//g),),tuple(v for v in S if v!=g),sg)
        def take(R,ps,rs,idx):
            if idx<len(S):
                g=S[idx]
                v=k//g
                start=rs[-1][1] if idx and S[idx-1]==g else 1
                for x in range(start,R//v+1):
                    yield from take(R-x*v,ps,rs+((g,x),),idx+1)
                return
            if len(ps)==len(P):
                if not R:yield ps,rs
                return
            i,r=P[len(ps)]
            for x in range(1 if len(ps)+1<len(P) else (R+r-1)//r,R//r+1):
                if not x:continue
                for z in self.division(i,x):
                    yield from take(R-x*r,ps+((i,r,z),),rs,idx)
        yield from take(init,head,(),0)
    @lru_cache(maxsize=100000)
    def trace(self,i,z,a,b,h):
        U=self.mul(self.pow(z,a),self.pow(self.inv(z),b))
        X=self.mul(self.pow(self.W(i),h),self.inv(self.prim(i)))
        v,m=divmod(self.tr(self.mul(U,X)),self.B[i])
        assert not m
        return v
    def moment(self,vals,a,b,h):
        ps,rs=vals
        return sum(r*self.trace(i,z,a,b,h) for i,r,z in ps)
    def coeff(self,k,v,X):
        a,b,h=X
        return self.moment(v,a,b,h)+sum((k//g)*x**(a+b) for g,x in v[1])
    def normalize(self,V):
        return tuple((i,r,(self.tr(z),z[1])) for i,r,z in V[0]),V[1]
    def assignments(self,base,data,sg):
        k=base[3]
        tests=sorted(product(range(4),repeat=3),key=sum)
        for v in self.raw(base,*data,sg):
            if all(self.coeff(k,v,X)%k==0 for X in tests):yield v
def audit(data):
    rows=0
    qlast=0
    for f,base,sp,rp in data:
        k=base[3]
        Z=OK(f)
        if f.c==5 and k==120:
            def W4(P,S):
                P=tuple((i,r,(1,0)) for i,r in P)
                S=tuple((g,1) for g in S)
                return Q(Z.coeff(k,(P,S),(0,0,4)),k)
            R,T=W4(*rp),W4(*sp)
            assert (R,T)==(4992457,23695) and (R-T)%4==2
            print('§12 W^4 by direct substitution',R,T)
        sign=list(Z.assignments(base,sp,True))
        assert sorted(Z.normalize(u) for u in sign)==sorted(ref.induction_values(f,base,sp))
        if not sign:continue
        rows+=1
        if f.c==5:continue
        pos=list(Z.assignments(base,rp,False))
        def checkpair(p,q,i,j,l):
            X=(i,j,l+j)
            a,b=[Z.coeff(k,v,X) for v in (p,q)]
            assert not a%k and not b%k
            return a>=abs(b) and not (a-b)%(k*(4 if not i%2 and not j%2 and not l%2 else 2))
        curr=list(product(pos,sign))
        counts=[len(sign),len(pos)]
        for j in [2,3]:
            curr=[(p,q) for p,q in curr if checkpair(p,q,j,0,0) and checkpair(p,q,0,j,0)]
            counts.append(len(curr))
        print('§12 c, supplement, assignment and comparison counts',f.c,sp,rp,counts)
        assert tuple(counts)==ref.lift_tests(f,base,sp,rp)
        for p,q in curr:
            assert (f.c,k)==(8,112)
            # Optional stress check. These additional bounds do not decide the case.
            assert all(checkpair(p,q,*y) for y in product(range(7),repeat=3))
            qlast+=1
    assert rows==6 and qlast==4
    assert not any((14+17*a+4*b+7*c)%8==0 for a,b,c in product([0,1],repeat=3))
    assert not any(a+21*b+20*c+14*d==28 for a,b,c,d in product([0,1],repeat=4))
    print('Four c=8 pairs remain after additional mixed powers 0..6. No half-mass subset.')
if __name__=='__main__':audit(run(from_bases()))
