"""An explicit lower bound on the reciprocal trace before descent."""
from bisect import bisect_left
from fractions import Fraction as Q
from functools import cache
from math import gcd, isqrt, lcm
from itertools import combinations_with_replacement

eps=Q(1,65536)
eta=Q(1,90)
B=Q(1,24)
cut=100000
low=Q(55,1000)
scale=10**12

def root(x):
    assert x>=0
    return Q(isqrt(int(scale**2*x))+1,scale)

def small(x):
    return Q(isqrt(int(scale**2*x)),scale)

def square(x):
    return isqrt(x)**2==x

def plus(x):
    return max(x,Q(0))

class Field:
    def __init__(self,c):
        self.c=c
        self.gcd2=gcd(c,2)
        self.gcd4=gcd(c,4)
        t,b,r={5:(3,5,5),8:(6,2,2),12:(4,6,3)}[c]
        self.b=b
        self.r=r
        self.O=1/(3*r+Q(101,100))
        self.limit=min(Q(self.gcd4,c),Q(4,c)-2*self.O)
        self.cross=Q(9,5) if c==5 else Q(4,c)
        self.a=2 if c==5 else 1
        self.T=[2,t]
        while self.T[-1]<10**300:
            self.T.append(t*self.T[-1]-self.T[-2])
        self.B=[b if i%2 else 1 for i in range(len(self.T))]
        self.C=[isqrt((z+2)//g) for z,g in zip(self.T,self.B)]
        self.step=[next(a for a in range(1,c+1) if a*a*g%c==0) for g in self.B]
        self.exact=[lcm(a,c//gcd(c,g*m)) for a,g,m in zip(self.step,self.B,self.C)]
        self.diff=[isqrt(c*(z-2)//g) for z,g in zip(self.T,self.B)]
        for z,g,m,u in zip(self.T,self.B,self.C,self.diff):
            assert g*m*m==z+2 and g*u*u==c*(z-2)

    def entries(self,H):
        for i in range(1,len(self.T)):
            if self.T[i]>=H:break
            for k in range(self.C[i]+1,int(self.C[i]/low)+1):
                if k%self.step[i]:continue
                w=Q(self.C[i],k)
                d=Q(self.diff[i],k)
                # F = 2/(w-d/sqrt(c)), keep if F<=H.
                if w*H<=2 or self.c*(w*H-2)**2<(d*H)**2:break
                if d*d>self.c*self.limit:continue
                if self.c==5 and k%2 and w*(self.T[i]-1)>8:continue
                yield (i,k,w,d,d*d/self.c)
        assert self.T[-1]>H

    @cache
    def lines(self,f,m):
        # m=2 permits a pair with nonrational indicator values.
        if m==2 and (f*f)%self.c:return ()
        ans=[]
        for b in range(0,isqrt(8*f//m)+1):
            if m==1 and b%2:continue
            s=Q(b,f)
            a=Q(m,2)*(2*s+Q(4,f)-1)**2
            if a<=B and 2*m*s*s<=1:ans.append((m*s,a,2*m*s*s,m*s*s*f))
        return tuple(ans)

    def auxiliary(self,length):
        # Static contribution to mass, indicator sum, deviation, and two norms.
        if length==1:
            for f in range(4,81,2):
                for b in range(isqrt(4*f)+1):
                    x=Q(b,f)
                    a=2*(x+Q(2,f)-1)**2
                    if a<=B and 2*x*x<=1:yield (f,),Q(2,f),(2*x,a,2*x*x,2*f*x*x)
            return
        def lists(n,least,total):
            if n==0:
                yield ();return
            for g in range(least,81,2):
                if length==4 and total+Q(n,g)<1-eps-root(self.limit*Q(9,5)):break
                if not self.lines(g,1) and not self.lines(g,2):continue
                for tail in lists(n-1,g,total+Q(1,g)):
                    yield (g,)+tail
        def tuples(fs):
            if not fs:
                yield (0,0,0,0);return
            for m in [1,2]:
                if fs[m-1:m]!=fs[:1]:continue
                for a in self.lines(fs[0],m):
                    for b in tuples(fs[m:]):
                        if a[1]+b[1]<=B and a[2]+b[2]<=1 and a[3]+b[3]<=8:
                            yield tuple(x+y for x,y in zip(a,b))
        for fs in lists(length,4,0):
            if length==2 and fs[0]!=fs[1]:
                if not any(square(fs[0]*fs[1]*x) for x in (1,self.c,self.b,self.c*self.b)):continue
            w=sum(Q(1,g) for g in fs)
            if w>=1:continue
            for o in set(tuples(fs)):yield fs,w,o

    def finite(self,options):
        # Use integer scaled bounds in the innermost two loops.
        rows=sorted(self.entries(cut),key=lambda a:a[2])
        sh=[(int(x[2]*scale),int(x[4]*scale)) for x in rows]
        ws=[a[0] for a in sh]
        width=int(eps*scale)+1
        cap=int(self.limit*scale)
        for i,a in enumerate(rows):
            if 3*ws[i]>=scale:break
            for j in range(i,len(rows)):
                r=scale-ws[i]-ws[j]
                if ws[j]>r:break
                if (cap-sh[i][1]-sh[j][1])*self.r*scale<plus(r-width-3)**2:continue
                t=max(j,bisect_left(ws,r-width-3))
                while t<len(rows) and ws[t]<r:
                    b,d=rows[j],rows[t]
                    if a[4]+b[4]+d[4]<=self.limit:
                        assert not 0<1-a[2]-b[2]-d[2]<=eps,(self.c,a,b,d)
                    t+=1
        for length in options:
            seen=set()
            for fs,w,o in options[length]:
                if fs in seen:continue
                seen.add(fs)
                ww=int(w*scale)
                for i in range(len(rows) if length==2 else 1):
                    r=scale-ww-(ws[i] if length==2 else 0)
                    if length==2 and ws[i]>r:break
                    t=max(i,bisect_left(ws,r-width-3))
                    while t<len(rows) and ws[t]<r:
                        row=rows[t]
                        a,x,y,z,b=rows[i] if length==2 else (0,0,0,0,0)
                        if length!=2 and row[0]<2:
                            t+=1;continue
                        if b+row[4]<=self.limit:
                            assert not 0<1-w-y-row[2]<=eps,(self.c,fs,row,(a,x))
                        t+=1
        return len(rows)

    def broad(self,options):
        # One remaining pair at F>cut, or two at F>1000.
        difficult=set()
        for length,rows in options.items():
            m=2 if length==2 else 1
            if m==1 and self.c==5:continue  # single active pair test in the text
            p=Q(1,1000 if m==2 else cut)
            for fs,w,(q,b,norm,cost) in rows:
                r=1-w
                if r<m*low:continue
                d=r-eps-2*m*p
                if d*d>m*self.limit:continue
                y=1-q
                if plus(abs(y+2*r-m)-eta-2*eps)**2>m*(B-b):continue
                if plus(abs(y)-eta)**2>min(m*(1-norm),r*(8-cost)):continue
                left=y-eta+self.a*d-2*root((8-cost)*m*p)
                if plus(left)**2>m*(self.cross-2*self.a*self.a*self.O):continue
                assert m==1
                difficult.add(fs)
        return sorted(difficult)

    @cache
    def dots(self,row):
        i,k,w,d,e2=row
        if k%self.exact[i] or k*self.C[i]*self.B[i]<2*self.c:return ()
        if self.c==5 and k%2:return ((w,-d,w*(self.T[i]-1)),)
        c=self.c
        h=k*self.B[i]
        out=[]
        # a/h = Q, b*c/h = sqrt(c)*epsilon.
        for a in range(-h,h+1):
            if c%2==0 and a%2:continue
            if c==8 and i==1 and a%4:continue
            if c==5 and i==1 and a%5:continue
            q=Q(a,h)
            if (q+2*w-1)**2>B or q*q>8*w:continue
            # Complete the norm square around b = a*d/(w*c).
            center=a*d/(w*c)
            radius=root((8*w-q*q)*(c*w*w-d*d))*h/(w*c)
            for b in range(int(center-radius)-1,int(center+radius)+2):
                if c==5 and (a-b)%2:continue
                e=Q(b*c,h)
                if e*e>self.gcd4:continue
                cost=(w*(c*q*q+e*e)-2*d*q*e)/(c*w*w-d*d)
                if cost<=8:out.append((q,e,cost))
        return tuple(out)

    def narrow(self,options):
        # I<=1000 and J>100000. Compute admissible bounds for the J-column.
        c=self.c
        cp=Q(1,cut)
        sr=root(c)
        rows=list(self.entries(1000))
        special=[((),Q(1,2),(0,0,0,0))] if c==5 else []
        for fs,w,(q,b,norm,cost) in options[2]+special:
            extra=int(not fs)
            for row in rows:
                i,k,z,d,d2=row
                r=1-w-z
                if r<low or Q(extra,20)+d2+(r-eps-2*cp)**2>self.limit:continue
                for t,e,R in self.dots(row):
                    y=1-q-t
                    if (t+2*z-1)**2+plus(abs(y+2*r-1)-eta-2*eps)**2>B-b:continue
                    if plus(abs(y)-eta)**2>min(1-norm-t*t,r*(8-cost-R)):continue
                    err=eta+2*root((8-cost-R)*cp)
                    left=plus(y-err+self.a*(r-eps-2*cp))
                    need=left**2+Q(extra,5)+(self.a*d+e)**2/c
                    if need>self.cross-2*self.a*self.a*self.O:continue
                    assert c==5,(self.c,fs,row,t,e)
                    A=int(i%3!=0)
                    for E in [0,1]:
                        if E and any((g&(g-1))==0 for g in fs):continue
                        for J in [0,1]:
                            count=A+E+J+extra
                            if not count:continue
                            h=A*z+J*r+Q(extra,2)
                            O=max(self.O,plus(h-eps)**2/(5*count)
                                   +(4*plus(1-h-eps)**2/(5*(4-count)) if count<4 else 0))
                            if O>Q(1,5) or need>self.cross-8*O:continue
                            if abs(A*(t-z)+J*(y-r)-Q(extra,2))>eta+eps:continue
                            if abs(abs(Q(extra,2)+A*(e+d)*(0,1,-1)[i%3])/sr-J*abs(y+r))>err+eps+2*cp+Q(1,10**10):continue
                            raise AssertionError((fs,row,t,e,y,E,J,h))
        return len(rows)

def run():
    assert 4*(3*eps+root(7*eps))<B and root(8*eps)<eta
    assert 2*low+root(8*low)<1-root(B)
    assert Q(4,80)+root(Q(32,80))<1-root(2*B)
    for c in (5,8,12):
        f=Field(c)
        options={i:list(f.auxiliary(i)) for i in (1,2,4)}
        a=f.finite(options)
        b=f.broad(options)
        d=f.narrow(options)
        print('Signed mass',c,tuple(map(len,options.values())),a,d,b)

if __name__=='__main__':
    run()
