"""One shared negative four, one moving pair of missed codegrees."""
from math import isqrt, lcm, gcd
from itertools import product
from triplane import dot, null, sphere
from fractions import Fraction as Q
from functools import cache
from collections import Counter
from twoforms import sf, ord2, v2
from twoextra import modes, seq, square
from tworanges import root
from tritails import short


def rho(t):
    return Q(t-2,t+2)


@cache
def small(c,B):
    # 2 B f square. f lies in the indicated squareclass.
    return tuple(f for f in range(8,5000) if square(2*B*f) and short(f,3))


def grid(c,i):
    # c = 5, 8, 12. i is the index of the missed pair.
    t,B,C=seq(c)[i]
    for b in range(2,80*C,2):
        r=Q(C,b)
        if r>=Q(1,2) or b*b*B%c or b*B*C%c:
            continue
        yield b,r


def scale(c,M,L,s):
    # Twice valuation at two of D.
    if c==12:
        u=[1] if M==6 else [2,4]
    else:
        u=[2+ord2(M)]
    return tuple(z-2*v2(s) for z in u if z>=2*v2(L*s)+ord2(M))


def first(cnt):
    for c,i in ((5,3),(8,1),(8,2),(12,1),(12,2),(12,3)):
        t,B,C=seq(c)[i]
        for M in (1,seq(c)[1][1]):
            j=i+1
            while (c==5 and j%3) or seq(c)[j][1]!=M:
                j+=1
            T=seq(c)[j][0]
            for b,r in list(grid(c,i)):
                for f in small(c,B*M):
                    s=Q(1,2)-Q(1,f)-r
                    if s<=0 or c*(s*s*rho(T)+r*r*rho(t))>1:
                        continue
                    L=lcm(f,b,4)
                    E=[e for e in scale(c,M,L,s) if e>=5 and e>2*ord2(f)
                       and e>=2*ord2(b)+ord2(B)]
                    if not E:
                        continue
                    cnt['mass']+=1
                    z=Q(1,4)-Q(1,f)
                    L0=s*s+r*r+2*Q(1,f*f)+Q(3,16)+z*z
                    if L0>=Q(7,8):continue
                    low=max(3*L0-Q(7,8)-s,Q(5,26)-2*s,
                            -2+4*s+2*(Q(3,4)-s)**2/(Q(7,8)-L0))
                    p=min(s/T,2/(s*L*L))
                    high=min(Y*root(Q(1,c))-x*s+2*x*p+2*root(8*p) for x,Y in modes(c) if x>=0)
                    if low>high:continue
                    if 1-Q(max(short(f,3)),f)-root(8*r)>high: continue
                    cnt['window']+=1
                    yield c,i,M,b,f,s,r,low,high


@cache
def misses(c,i,b):
    t,B,C=seq(c)[i]
    r=Q(C,b)
    L=isqrt(B*(t-2)//c)
    out=[]
    # y is the coefficient of sqrt(c) in x−x'.
    for y in range(-isqrt(8*C*b*B//c),1+isqrt(8*C*b*B//c)):
        W=Q(c*y*y,b*b*B)
        H=root(8*r-W)
        center=Q(c*L*y,C*B)
        for x in range(int((center-2*b*H/C)//1),1+int((center+2*b*H/C)//1)):
            if x%2 or (x*x-c*y*y)%(16 if c%2 else 8):continue
            U=Q(C*x*B-c*L*y,2*b*B)
            cost=(W+U*U)/r
            if cost>8: continue
            shift=x*r-2*U
            op=tuple(((j*r+U)**2*(t-2)-4*(j*r+U)*shift+4*W)/(t+2)
                     for j,z in modes(c))
            if any(c*a>z*z for a,(j,z) in zip(op,modes(c))):
                continue
            out.append((x,y,U,cost,op))
    return tuple(out)


def angle(cnt):
    for c,i,M,b,f,s,r,low,high in first(cnt):
        for x,y,U,cost,op in misses(c,i,b):
            for R in (6,8):
                for h in short(f,1 if R==8 else 3):
                    q=1-Q(h,f)-U
                    if not low<=q<=high:continue
                    if q*q+U*U+Q(3*h*h,f*f)>1:continue
                    A=R-Q(h*h,f)-cost
                    W=s*A-q*q
                    if not square(c*M*W):continue
                    cnt['angle']+=1
                    yield c,i,M,b,f,x,y,U,cost,op,R,h,s,q,W




@cache
def planes(c,i,b,f,shared=False):
    t,B,C=seq(c)[i]
    L=isqrt(B*(t-2)//c)
    g=b*B*C
    s=Q(1,2)-Q(1,f)-Q(C,b)
    out=[]
    for z in sphere((),g//c,0):
        for a in sphere((),g,2):
            if dot(a,z)!=b*L:continue
            if any((u-c*v)%2 for u,v in zip(a,z)):continue
            if min(a)>=0:continue
            if not shared and any((u*u-c*v*v)%(16 if c%2 else 8) for u,v in zip(a[3:],z[3:])):continue
            for lam in sphere((a,z),f,1):
                if lam[4]%2 or min(lam)>=0:continue
                if shared and (lam[3]%2 or lam[1]%2!=1 or lam[2]%2!=(f%4==2)):continue
                v0=null((a,z,lam))
                if not v0 or len(v0[1])!=2:continue
                w=v0[1][-1][1]
                if min(w)<0:continue
                v=tuple(x//gcd(*w) for x in w)
                N=dot(v,v)
                if Q(N,s)%1:continue
                if sf(int(N/s))!=sf(c*2*B*f):continue
                H=(Q(1),)+tuple(-(Q(x,f)+Q(y*B*C-c*L*d,2*b*B))/s
                                for x,y,d in zip(lam[1:],a[1:],z[1:]))
                if any(not t and (h<=1 or h%1) for t,h in zip(v[1:],H[1:])):continue
                out.append((a,z,lam,H,v,N))
    return tuple(out)


def solutions(cnt):
    for key in angle(cnt):
        c,i,M,b,f,x,y,U,cost,op,R,h,s,q,W=key
        for a,z,lam,H,v,N in planes(c,i,b,f):
            cnt['planes']+=1
            for e in product([1],[1],(1,-1) if R==8 else [0],(1,-1),(1,-1)):
                if (dot(e,a),dot(e,z),dot(e,lam))!=(x,y,h):continue
                if W*N!=s*dot(e,v)**2:continue
                cnt['signs']+=1
                yield key,(a,z,lam,H,v,N),e


def cap(s,H,v,N):
    p,q=s.numerator,s.denominator
    bounds=[]
    for x,y in zip(H,v):
        if not x*y:continue
        a=x*x-y*y/(s*N)
        b=x*y/(s*N)
        L=lcm(a.denominator,b.denominator)
        a,b=int(a*L),int(b*L)
        C=L*q*q*(4*N*p*b*b+q*a*a)
        bounds.append((C+abs(a))//abs(b))
    # Every surviving plane has at least one such coordinate.
    assert bounds
    return min(bounds)


def last(key,plane,e,cnt):
    c,i,M,b,f,x,y,U,cost,op,R,h,s,q,W=key
    a,z,lam,H,v,N=plane
    T=seq(c)[1][0]
    t0,t=2,T
    n=1
    top=cap(s,H,v,N)
    while (t-2)*s*N<=top**2:
        cnt['index']=max(cnt['index'],n)
        if n>i:
            if square((t-2)*s*N) and square(Q(t+2,M)):
                k=isqrt((t+2)//M)/s
                if k%b==0 and k%f==0 and k*M%(b*seq(c)[i][1])==0:
                    m=isqrt(int((t-2)*s*N))
                    cnt['bound']+=1
                    tr=tuple(2*A+B*m/(s*N) for A,B in zip(H,v))
                    nm=tuple(A*A+(A*B*m-B*B)/(s*N) for A,B in zip(H,v))
                    if all(X>=0 and X%1==0 and Y%1==0 and Y and k*k*M%Y==0
                           and square((X*X-4*Y)/c) for X,Y in zip(tr,nm)):
                        cnt['norms']+=1
                        if all(c*(v0+rho(t)*(j*s+q-2*s*dot(e,v)/m)**2)<=y0*y0
                               for v0,(j,y0) in zip(op,modes(c))):
                            yield n,k,tr,nm
        n+=1
        t0,t=t,t*T-t0




def run():
    cnt=Counter()
    out=[]
    for key,plane,e in solutions(cnt):
        c,i,M,b,f,*_=key
        for n,k,tr,nm in last(key,plane,e,cnt):
            a,z,lam,H,v,N=plane
            assert tr[3]!=tr[4]
            order=(1,2,3,4) if tr[3]<tr[4] else (1,2,4,3)
            rows=tuple(tuple(int(v[j]) for j in order) for v in (tr,nm,a,z,lam))
            out.append(((c,i,b,f,n,int(k)),rows))
    assert len(out)==2 and out[0]==out[1]
    assert out[0]==((8,1,8,16,2,32),(
        (6,4,4,8),(1,-4,-4,8),(2,0,0,-4),(1,0,-1,-1),(-1,2,-2,0)))
    print("Two fixed points, shared negative four, moving pair",sorted(cnt.items()))
    print("After exchanging fixed positions",out[0])


if __name__=="__main__":
    run()
