"""Quadratic matrix case: a second moving pair. Integer units and scales."""
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, isqrt
from collections import Counter

from integral import divisors

FIRST={5:3,8:6,12:4}
ODD={5:5,8:2,12:6}


def units(c,N=100):
    x=FIRST[c]
    T=[2,x]
    for i in range(2,N+1):
        T.append(x*T[-1]-T[-2])
    B=[ODD[c] if i%2 else 1 for i in range(N+1)]
    C=[isqrt((t+2)//b) for t,b in zip(T,B)]
    assert all(b*k*k==t+2 for b,k,t in zip(B,C,T))
    return T,B,C


def ranges(c):
    return {5:range(4,11),8:range(5,10),12:[5]}[c]


def pair(c,B,C,k):
    return not (k*k*B%c or k*B*C%c)


def gaps(c,T,B,n):
    for e in range(n):
        for q in range(1,51):
            a,r=divmod(q*q*B[e],B[n])
            if r or q*B[e]%B[n]:
                continue
            d=a*(T[n-e]-2)
            if d>=2500:
                break
            if d%c or isqrt(d//c)**2*c!=d or a>=1+(T[n-e]-2)+1:
                continue
            yield e,q,d


def signed(c):
    T,B,C=units(c)
    # C_n increases separately on the two parities.
    assert min(C[-2:])>4*2500**4
    for n in range(3,len(T)-1):
        if C[n]>4*2500**4:
            continue
        for e,q,d in gaps(c,T,B,n):
            # L=1 in the signed determinant calculation.
            assert d%B[e]==0
            x=isqrt(d*(T[e]-2)//B[e])
            assert x*x*B[e]==d*(T[e]-2)
            g=gcd(d//B[e],x,C[e]*(T[e]-2))
            for l in divisors(g):
                for j in range(2,n):
                    if l*B[e]%B[j]:
                        continue
                    M=l*l*B[e]//B[j]
                    if M<=1:
                        continue
                    A=C[e]+l*C[j]
                    bound=gcd(g*(T[e]-T[j]),4*d*d*(M-1)//B[e])
                    if bound<A:
                        continue
                    for bp in range(4,201):
                        if A%(bp-2):
                            continue
                        k=bp*(A//(bp-2))
                        if bound%k or k%l or k%q:
                            continue
                        dscale=k//q
                        if dscale*dscale*B[n]%2:
                            continue
                        if not all(pair(c,B[i],C[i],r) for i,r in
                                  ((n,dscale),(e,k),(j,k//l))):
                            continue
                        s=Q(C[n],dscale)
                        t=Q(C[e],k)
                        v=Q(l*C[j],k)
                        if s<=t or t<=Q(1,50) or s>Q(51,100):
                            continue
                        H=t*t+v*v-Q(4,k*k*B[e])-Q(4*l*l,k*k*B[j])
                        if c*H>gcd(c,4) or (1-Q(2,bp)-s)**2<Q(4*l*l,k*k*B[j]):
                            continue
                        yield (n,dscale,s,e,j,k,bp,H)


def compare(c):
    T,B,C=units(c)
    count=0
    out=[]
    for n,kd,s,e,j,k,bp,H in signed(c):
        count+=1
        for b in ranges(c):
            if (b%2 or bp%2) and b!=bp or k%b:
                continue
            z=1-Q(2,b)-s
            if z<=0:
                continue
            for m in range(n-2,0,-2):
                f=Q(C[m],z)
                if f%1 or k%f or not pair(c,B[m],C[m],int(f)):
                    continue
                f=int(f)
                if f==2 and m==1 or c==8 and f==4 and m==1:
                    continue
                O=s*s+z*z-Q(4,kd*kd*B[n])-Q(4,f*f*B[m])
                if c*O>gcd(c,2) or c*(2*O+H)>4:
                    continue
                if (s*(T[n]-2)+z*(T[m]-2))%1:
                    continue
                out.append((b,n,kd,m,f,bp,e,j,k))
    return count,out


def positive():
    T,B,C=units(5)
    for b in ranges(5):
        M=1 if b%2 else isqrt(b*b//2)
        for m in range(1,9):
            for k in range(3,581):
                if not pair(5,B[m],C[m],k):
                    continue
                z=Q(C[m],k)
                s=1-Q(2,b)-z
                if s<=0 or z<=Q(3,100):
                    continue
                if 5*(s*s+z*z-4*s*s/(T[m+2]+2)-Q(4,B[m]*k*k))>1:
                    continue
                p=s/T[m+2]+z/T[m]
                t=4*(s+z)+1-Q(2*M,b)-Q(18974,10000)-8*p
                if t>0 and t*t>24*p:
                    continue
                yield b,m,k


def phi(t,x=1,y=0):
    while t>0:
        x,y=y,x+y
        t-=1
    while t<0:
        x,y=y-x,x
        t+=1
    return x,y


class Frame:
    def __init__(self,b,m,k):
        self.b=b
        self.m=m
        self.k=k
        self.B=5 if m%2 else 1
        self.D=b*k
        self.P,self.R=phi(-(m//2))
        if m%2:
            self.gram=k,0,k
            self.I=1,0,1
        else:
            assert k%5==0
            self.gram=3*k//5,-k//5,2*k//5
            self.I=2,1,3
        self.A=self.D-2*k-b*self.inner(self.P,self.R,self.P,self.R)
        self.s=Q(self.A,self.D)
        self.Y=self.A*self.D*5*self.B
        assert self.A>0

    def inner(self,p,q,u,v):
        l,r,h=self.I
        return p*(u*l+v*r)+q*(u*r+v*h)

    def candidates(self,pair):
        PP,PQ,QQ=self.gram
        P,R=self.P,self.R
        b,k,A=self.b,self.k,self.A
        sizes=[]
        for t in range(-isqrt((2*b-4)//(1+pair)),isqrt((2*b-4)//(1+pair))+1):
            j=b*pair
            for L in range((t+j)%2,b,2):
                if 2*L<t*t+j:
                    continue
                if b==4:
                    if pair and (abs(t),L)!=(1,3):
                        continue
                    if not pair and (abs(t),L) not in ((1,3),(0,2),(0,0)):
                        continue
                sizes.append((t,L))
        def interval(n):
            n=isqrt(n//(1+pair))
            return range(-n,n+1)
        for p in interval(PP-P*P):
            for q in interval(QQ-R*R):
                x=b*(k-self.inner(p,q,p,q))
                y=b*self.inner(p,q,P,R)
                if x<=0:
                    continue
                for t,L in sizes:
                    u=y+k*t
                    z=5*self.B*(A*(x-k*L)-u*u)
                    if z>0 and isqrt(z)**2==z:
                        yield p,q,t,L,isqrt(z),u

    def entry(self,x,y):
        p,q,t,L,r,u=x
        a,c,T,J,v,w=y
        num=-self.b*(5*self.B*(self.b*self.A*self.inner(p,q,a,c)+u*w)+r*v)
        m,d=divmod(num,self.Y)
        if d or m*m>L*J:
            return None
        return m

    def planes(self):
        from ncplanes import moments
        b=self.b
        P,R=self.P,self.R
        pp,pq,qq=self.gram
        target=(pp-P*P,qq-R*R,2*b-4,4*b-2,self.Y,pq-P*R,-2*P,-2*R,0,0,0)
        singles=list(self.candidates(0))
        if not singles:
            return
        mom=[moments(u[:5]) for u in singles]

        @lru_cache(None)
        def compatible(i,j):
            return self.entry(singles[i],singles[j]) is not None

        def build(n,opts,res,chosen):
            pp,qq,tt,LL,yy,pq,pt,qt,py,qy,ty=res
            if (min(pp,qq,tt,LL,yy)<0 or pq*pq>pp*qq or pt*pt>pp*tt
                    or qt*qt>qq*tt or py*py>pp*yy or qy*qy>qq*yy or ty*ty>tt*yy):
                return
            for h,i in enumerate(opts):
                if n==1:
                    if mom[i]==res:
                        yield chosen+(singles[i],)
                    continue
                a=tuple(x-y for x,y in zip(res,mom[i]))
                if min(a[:5])<0:
                    continue
                nxt=tuple(j for j in opts[h:] if compatible(i,j))
                if nxt:
                    yield from build(n-1,nxt,a,chosen+(singles[i],))

        for d in self.candidates(1):
            res=tuple(x-2*y for x,y in zip(target,moments(d[:5])))
            opts=tuple(i for i,u in enumerate(singles) if self.entry(d,u) is not None)
            for v in build(5,opts,res,()):
                yield v+(d,)

    def triple(self,x,y,z):
        p,q=x[:2]
        a,d=y[:2]
        u,v=phi(self.m//2,p*a+q*d,p*d+a*q+q*d)
        return Q(self.inner(u,v,*z[:2]),self.k)

    def heights(self,v):
        from itertools import combinations_with_replacement
        from ncstatic import congruence
        L=v+v[-1:]
        p,q,t,l,r,u=zip(*L)
        s,b=self.s,self.b
        w=[x//gcd(*r) for x in r]
        W=sum(x*x for x in w)
        a=[Q(-x,self.A) for x in u]
        i=w.index(min(w))
        for j in range(w[i]):
            z=(j-2*a[i])/w[i]
            z-=z//1
            if all((2*x+z*y)%1==0 for x,y in zip(a,w)):
                break
        else:
            return
        G=[[l[i] if i==j else self.entry(L[i],L[j]) for j in range(7)] for i in range(7)]
        H=[[2*G[i][j]-t[i]*t[j] for j in range(7)] for i in range(7)]
        star=[0,1,2,3,4,6,5]
        k0=(0,1)
        for i in range(7):
            k0=congruence(*k0,a[i]*a[i]-w[i]**2/(s*W)+z*a[i]*w[i],a[i]*w[i])
            if not k0:
                return
        for i,j,k in combinations_with_replacement(range(7),3):
            h2=sum(H[i][u]*(H[j][v]*H[k][x]-H[j][x]*H[k][v])
                   for u,v,x in ((i,j,k),(j,k,i),(k,i,j)))
            h=isqrt(h2)//(2*b)
            if h*h*4*b*b != h2:
                return
            scalar=(s*a[i]*a[j]*a[k]+(a[i]*w[j]*w[k]+a[j]*w[i]*w[k]+a[k]*w[i]*w[j])/W
                    +self.triple(L[i],L[j],L[k]))
            matrix=Q(t[i]*G[j][star[k]]+t[j]*G[i][star[k]]
                     +t[k]*G[i][star[j]]-t[i]*t[j]*t[k],2*b)
            v=Q(w[i]*w[j]*w[k],W)
            k0=congruence(*k0,scalar+matrix+Q(h,2)+v*z,v)
            if not k0:
                return
        start,step=k0
        return z+start or Q(step),step,a,w,W

    def resultants(self,h):
        from math import lcm
        z,step,a,w,W=h
        s=self.s
        A=W*step**2/s
        B=2*z*step*W/s
        C=(s*W*z*z+4)/s**2
        for x,y in zip(a,w):
            if not x:
                continue
            u=x*x+x*y*z-y*y/(s*W)
            v=x*y*step
            assert u%1==v%1==0
            R=(A*u*u-B*u*v+C*v*v)*lcm(A.denominator,B.denominator,C.denominator)
            assert R>0 and R%1==0
            yield int(R),int(u),int(v)

    def candidates_z(self,h):
        z,step,a,w,W=h
        R,u,v=min(self.resultants(h))
        for d in divisors(R):
            for t in (d,-d):
                j,r=divmod(t-u,v)
                if r or j<0:
                    continue
                y=z+j*step
                if ((self.s*W*y*y+4)/self.s**2)%t==0:
                    yield y


def fib(h,y,s):
    z,step,a,w,W=h
    return any(2*u+t*y==1 and u*u+u*t*y-t*t/(s*W)==-1
               for u,t in zip(a,w))


def run():
    for c in FIRST:
        count,d=compare(c)
        print('  Two signed pairs',c,count,d)
        assert d==([(4,6,60,2,15,4,0,4,60)] if c==5 else [])
    # Remaining dimension at a prescribed signed spectrum, without
    # assuming divisibility of each dimension into D.
    A=Frame(4,2,15)
    cases=[]
    for v in A.planes():
        h=A.heights(v)
        if not h:
            continue
        z,step,a,w,W=h
        y=Q(20,9)
        assert 320==A.s*W*y*y
        if (y-z)%step==0:
            assert fib(h,y,A.s)
            cases.append((z,step,W))
    print('  At T_n=322, heights (start, step, W):',cases)
    assert len(cases)==1

    cnt=Counter()
    res=[]
    for b,m,k in positive():
        cnt['spectra']+=1
        A=Frame(b,m,k)
        for v in A.planes():
            cnt['planes']+=1
            h=A.heights(v)
            if not h:
                continue
            cnt['heights']+=1
            z,step,a,w,W=h
            for y in A.candidates_z(h):
                cnt['divisors']+=1
                r=A.s*W*y*y
                if r%1 or r*(r+4)%5 or 5*isqrt(int(r*(r+4)/5))**2!=r*(r+4):
                    continue
                cnt['square']+=1
                T,B,C=units(5)
                if r<T[m+2]-2 or 5*(r*A.s*A.s/(r+4)+Q(T[m]-2,B[m]*k*k))>1:
                    continue
                assert fib(h,y,A.s)
                res.append((b,m,k,int(r),y))
    print('  Two ordinary pairs',dict(cnt))
    print('  Before excluding a dimension phi, (b,m,k_F,r,height):')
    for b,m,k,r,y in res:
        print('   ',b,m,k,r,str(y))
    assert len(res)==3


if __name__=='__main__':
    run()
