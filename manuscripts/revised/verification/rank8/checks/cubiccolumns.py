"""Cubic signed column inequalities."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement,product
from math import gcd,isqrt
from collections import Counter

from cubiclarge import scalar,local

def rows():
    # The pair of twelves fails at three.
    for row in scalar(7):
        f,g,a,b=row
        if f==g==12:continue
        if local(7,*row) and (1-a)*g+(1-b)*f:
            yield row


def v2(n):
    return (n&-n).bit_length()-1


def power(n):
    return n& (n-1)==0


def blocks(row):
    f,g,a,b=row
    r,s=v2(f),v2(g)
    u=max(r,s)
    if f%2==0 and g%2==0:
        for j,(e,d) in enumerate(((r,s),(s,r))):
            if d<=e:
                yield (0,1,j,1-j),e,d
        if (f+g-2*(a-b))%8:
            return
    B=0,0,f%2,g%2
    for e in range(u,2*u+1):
        if (3+(e==r)+(e==s))%2:
            yield B,e,e
        else:
            for d in range(2,e):
                yield B,e,d


def schur(a,b,c,x,y):
    # Infimum z such that ((z,x,y),(x,a,b),(y,b,c)) is PSD.
    d=a*c-b*b
    if a<0 or c<0 or d<0:
        return None
    s=c*x*x-2*b*x*y+a*y*y
    if d>0:
        return Q(s,d)
    if s:
        return None
    if a:
        return Q(x*x,a)
    if c:
        return Q(y*y,c)
    return None if x or y else Q(0)


def spectral(row,C,V):
    f,g,a,b=row
    def matrix(W):
        return f*W[0][2],g*W[0][3],g*W[1][2]
    N=(f*f,0,g*g)
    A,D=matrix(C),matrix(V)
    u,v=f,g
    i,j=1,1
    norms=[]
    for r,t,k in ((1,0,-1),(1,2,1),(1,-2,1)):
        h=r+t+k
        M=tuple(8*(r*n+t*y+k*z)-h*w for n,y,z,w in zip(N,A,D,(u*u,u*v,v*v)))
        x=3*(8*(t*i+k*a)-h*u)
        y=3*(8*(t*j+k*b)-h*v)
        q=schur(*M,x,y)
        if q is None:
            return
        value=(q+9*h)/24-r
        if k==-1:
            value=-value
        norms.append(value)
    return tuple(norms)


def psd(M):
    assert all(M[i][j]==M[j][i] for i in range(len(M)) for j in range(i))
    while M:
        a,*r=M[0]
        if a<0:return False
        if not a:
            if any(r):return False
            M=[w[1:] for w in M[1:]]
        else:
            M=[[a*x-y*z for x,z in zip(w[1:],r)] for w,y in zip(M[1:],r)]
    return True


def restricted(row,C,V):
    # Signed induction removed from the four columns of S, ST^2 S.
    f,g=row[:2]
    wt=(3,3,1,1)
    U=tuple(c if i%2==0 else (c[0],c[1],c[3],c[2]) for i,c in enumerate(C+V))
    n=len(C)
    def entry(i,j):
        s,t=i%n,j%n
        if i//n==j//n:
            x=(f,g)[s]**2 if s==t else 0
        else:
            x=U[s][t+2]*(f,g)[t]
        return x-sum(a*b*m for a,b,m in zip(U[i],U[j],wt))
    return psd([[entry(i,j) for j in range(2*n)] for i in range(2*n)])


@lru_cache(None)
def records(f,g,a,B,e,d,second):
    # A single column. Order of entries is P, H, self, other.
    # Group by the common off-diagonal entry times gcd(f,g).
    u=v2(f)
    r=a if second else 1
    size=sum(w for w,h in zip((3,3,1,1),B) if h==B[2])
    step=2 if second and (size>4 or u<3) else 1
    out={}
    j=f//gcd(f,g)
    for k in range(-f,f+1):
        if k%step or (k<<d)%(1<<u):
            continue
        if not second:
            if (power(f) or B[2]==0) and (k%2)!=(e==d):
                continue
            if B[1]==0 and ((k<<d)>>u)%2!=(e==u):
                continue
        D=f-3*r-3*k
        z=f*f-3*(r*r+k*k)
        if z<0:continue
        for m in range(-f,f+1,j):
            l=D-m
            if m%step or l%step or l*l+m*m>z:continue
            if not second:
                if power(f) or B[2]==0:
                    if l%2!=(e==u) or m%2!=(v2(g)==e):continue
                if B[3]==0 and ((m<<v2(g))>>u)%2!=(u==e):continue
                if v2(f)==0:
                    p={7:7,9:3,13:13,25:5,27:3,29:29}[f]
                    if p*(f*f-z+l*l+m*m)>f*f+(p-1)*f*l:continue
            w=r,k,l,m
            if power(f) and any(sum(t*i for t,i,h in zip(w,(3,3,1,1),B) if h==b)!=f*(B[2]==b) for b in set(B)):
                continue
            out.setdefault(m//j,[]).append(w)
    return out


def joined(row,B,e,d,second,prev=None):
    f,g,a,b=row
    P,R=[records(i,j,x,Y,e,d,second and i%2==0)
         for i,j,x,Y in ((f,g,a,B),(g,f,b,(B[0],B[1],B[3],B[2])))]
    for key in P.keys()&R.keys():
        for c,r in product(P[key],R[key]):
            if second and ((f%2 and c!=prev[0]) or (g%2 and r!=prev[1])):
                continue
            yield c,r


def trcols(row,C,V):
    f,g=row[:2]
    return tuple((u,i) if j%2==0 else ((u[0],u[1],u[3],u[2]),i)
                 for j,(u,i) in enumerate(zip(C+V,(f,g,f,g))))


def congruent(row,e,d,rec,extra=()):
    f,g=row[:2]
    U=[(u[0]*v[0],u[1]*v[1],-u[2]*v[2]*f-u[3]*v[3]*g,1<<(v2(i)+v2(j)))
         for (u,i),(v,j) in combinations_with_replacement(rec,2)]
    U+=[(1,0,1<<e,2<<e),(0,1,1<<d,2<<d)]+list(extra)
    # Choose the equation with strongest condition on the first variable.
    m=1
    for a,b,c,q in U:
        l=gcd(a,q)
        if b%l==0:
            if c%l:return False
            if q//l>m:
                m=q//l
                inv=pow(a//l,-1,m)
                w=b//l*inv
                s=c//l*inv
    h,y=0,1
    for a,b,c,q in U:
        r=b-a*w
        t=c-a*s
        q=gcd(q,a*m)
        k=gcd(q,r)
        if t%k:return False
        mod=q//k
        if mod>1:
            b0=t//k*pow(r//k,-1,mod)%mod
            if (b0-h)%min(y,mod):
                return False
            if mod>y:
                h,y=b0,mod
    return True


@lru_cache(None)
def region(row):
    f,g,a,b=row
    T=1-Q(1,f)-Q(1,g)
    Y=1-Q(a,f)-Q(b,g)
    def interval(k,r):
        # x*x+(k-x)**2/4 <= r
        u=4*(5*r-k*k)
        if u<0:return None
        t=Q(1+isqrt((10**14*u.numerator)//u.denominator),10**7)
        return (k-t)/5,(k+t)/5
    lines=[(Q(-2),Q(1,2),Q(20)),(Q(-1),Q(1,8),Q(20))]
    for j in [Q(0),Q(1,2),Q(1),Q(2),Q(3),Q(5),Q(8)]:
        n=(j*j+j+1)/7
        if j==1:n-=Q(2,75)
        v=interval(j*T+Y,n+Q(1,2000)*(1+j))
        if v is None:return
        lines.append((-j,)+v)
    w=interval(T,Q(1,7)+Q(1,10**6))
    if w is None:return
    r=2*(1-3*(Q(a,f)**2+Q(b,g)**2))-Y*Y
    if r<0:return
    v=Q(1+isqrt((10**14*r.numerator)//r.denominator),10**7)
    lines.append((0,(Y-v)/2,(Y+v)/2))
    return w,lines


def limits(row,B,tests):
    # In every triple (s,l,h), l+s*t <= Q <= h+s*t.
    base=region(row)
    if not base:return
    (l,h),lines=base
    upper,pl,mi=tests
    L=lines+[(0,-20,upper),(-2,pl,20),(2,mi,20)]
    if B[1]:
        j=2+B[2]
        r=Q(1-row[j],row[j-2])
        L.append((1,r,r))
    for p,j,_ in L:
        for q,_,k in L:
            if p==q:
                if j>k:return
            elif p>q:
                h=min(h,Q(k-j,p-q))
            else:
                l=max(l,Q(k-j,p-q))
    if l<=h:return (l,h),L


def tabs(row):
    for B,e,d in blocks(row):
        for C in joined(row,B,e,d,False):
            if row[0]==7:
                _,k,l,m=C[0]
                if l!=4 and l+3*k!=7:continue
                if l==4 and k==0 and row[1]%7==0:continue
            if (e+d+v2(row[0])+v2(row[1]))%2:continue
            for V in joined(row,B,e,d,True,C):
                if not restricted(row,C,V):continue
                if any(sum(i*(c-v) for i,c,v,z in zip((3,3,1,1),u,r,L) if z==1) for u,r,L in zip(C,V,(B,(B[0],B[1],B[3],B[2])))):continue
                t=spectral(row,C,V)
                if not t:continue
                l=limits(row,B,t)
                if not l:continue
                rec=trcols(row,C,V)
                if not congruent(row,e,d,rec):continue
                yield B,e,d,C,V,rec,l


def run():
    sig=Counter()
    split=Counter()
    for row in rows():
        for B,e,d,C,V,rec,area in tabs(row):
            sig[row]+=1
            if B[1]:
                split[row]+=1
    print("Signed columns at seven",len(sig),sum(sig.values()),sorted(sig.items()))
    print("Two signed blocks of four",sorted(split.items()))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
