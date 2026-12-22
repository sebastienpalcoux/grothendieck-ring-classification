"""Recovering the possible values of alpha, then testing their projections."""
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, prod
from quartic_field import (ONE, Field, scale, plus, minus, hnf, divide, rays,
                           fourier_num, galois_units)
from quarticsignedmixedlists import table, divs


def dbin():
    db=defaultdict(lambda:defaultdict(list))
    for (ds,o,w,n,M,X,l,r),ss in table():
        for h,V,F,cap in ss:
            db[ds,o][w,n,h].append((V,F,cap))
    return db
def rays0(K,M,G,c):
    for v,z in rays(K,M*M,M*G,M*G):
        c['rays']+=1
        if v[0]>=16*M:continue
        if any(K.sign(minus(v,x))<=0 for x in K.orbit(v)[1:]):continue
        for t in K.orbit(v)[1:]:
            if K.sign(minus(t,ONE))>=0 or any(K.sign(minus(x,t))<=0 for x in K.orbit(t)[1:]):continue
            c['TP']+=1
            yield t,z
def bdata(K,rows):
    R=max(n*h**3*16//w[0]+1 for w,n,h in rows)
    G=min(R,130 if K.ds[2]>=100 else 4000 if K.ds[2]>=24 else 100000)
    while G>1 and all(sum(K.sign(minus(scale(x,h),scale(ONE,(G+1)//2)))>0 for x in K.orbit(w)[1:])<2 for w,n,h in rows):G=(G+1)//2
    return R,G

def pn(K,a,X):
    # Tr(a X)
    num=sum(b*c*d for b,c,d in zip(a,X,K.diagonal))
    assert num % 64 == 0
    return num//64
def front(K,rows,c):
 R,G=bdata(K,rows)
 arg=[]
 for (w,n,h),ss in rows.items():
    a=K.adjugate(w)
    M=a[0]//(4*n)
    norm=n*h**4
    # tr(v/w) < M
    z=n*h**3*16//w[0]+1
    groups=defaultdict(list)
    for V,F,cap in ss:
        groups[tuple(sorted(set(v.i for v in V)))].append((V,F,cap))
    arg.append((z,w,n,h,M,a,norm,groups))
 arg.sort(key=lambda k:k[0]);R0=[16*x[0] for x in arg]
 for v,m in rays0(K,R,G,c):
    a0=v[0]
    for z,w,n,h,M,a,norm,groups in arg[bisect_right(R0,a0):]:
        if norm%(m*K.disc):continue
        y=pn(K,a,v)
        if y>=n*M:continue
        assert y>0 and y%n==0
        y//=n
        upper=min((M-1)//y,isqrt(isqrt(norm//(K.disc*m))))
        if upper<=0:continue
        c['candidates']+=1
        # denominator of Tr((g(1/W)-1/W)*translated α)
        gg=K.orbit(v)
        xy=tuple(pn(K,a,t)//n for t in gg)
        assert xy[0]==y
        for axes,ss in groups.items():
            if len(axes)==1:
                i=axes[0];j,k=[z for z in (1,2,3) if z!=i]
                g=gcd(h,xy[i]-xy[0],xy[j]-xy[k])
            else:
                i,j=axes;k=6-i-j
                g=gcd(h,xy[0]+xy[k]-xy[i]-xy[j])
            a1=h//g
            if a1>upper:continue
            c['one']+=1
            low=max(1,(h-isqrt(M*h)-1)//(2*y))
            if upper//a1<500:
                vals=(k for k in range((low+a1-1)//a1*a1,upper+1,a1) if h%k==0)
            else:
                vals=(k*a1 for k in divs(g) if low<=k*a1<=upper)
            b=K.mul(a,v)
            P=fourier_num(K,b)
            RQ=fourier_num(K,a);Z=32*n*n*h*h
            for k in vals:
                if norm%(K.disc*k**4*m) or norm<5*K.disc*k**4*m:continue
                if any(d*(x+2*f*k*k)>4*Z or d*f*k*k>gcd(d,2)*Z or d*x*Z>(2*Z-d*f*k*k)**2 for d,x,f in zip(K.ds,RQ,P)):continue
                s=k*y
                if (h-2*s)**2>M*h:continue
                if K.sign(minus(scale(v,k),ONE))>=0:continue
                if any(K.sign(minus(b,b0))>=0 for b0 in K.orbit(b)[1:]):continue
                r=K.mul(w,K.adjugate(v))
                if any(x%(m*k) for x in scale(r,h)):continue
                U=divide(scale(r,h),m*k)
                if not K.integral(U):continue
                if len(axes)==1 and xy[i]<y:continue
                c['p']+=1
                yield (w,n,h),axes,k,v,m,U,ss

def extra(ds,o,r,c):
    (w,n,h),axes,k,v,m,D,ss=r
    K=Field(ds,o);a=K.adjugate(w);U=galois_units(K,w,a,n)
    A=scale(v,k);T=K.orbit(A)
    p=K.mul(A,a)
    if len(axes)==1:
        i=axes[0];j,l=[z for z in (1,2,3) if z!=i]
        Y=[minus(U[i],ONE),minus(U[j],U[l])]
    else:
        i,j=axes;l=6-i-j
        Y=[minus(plus(ONE,U[l]),plus(U[i],U[j])),K.mul(minus(U[i],ONE),minus(U[j],ONE))]
    c['input']+=1
    s=F(p[0],4*n*h);t=F(a[0],4*n*h)
    W=max(abs(1-2*t),1-4*(1-t)+(1-t)**2/(s*(1-s)),6*s*s-6*s+2-t)
    if W>1:return
    c['qlo']+=1
    B=[ONE]+[g for t1 in T+U[1:] for g in K.orbit(t1)]
    for step in (1,2,3):
        if any(pn(K,a,K.mul(b,y))%(n*h) for y in Y for b in B):return
        c[step]+=1
        B=hnf([K.mul(b,g) for b in B for g in B])
        if step==3:break
    disc=4**4*prod(K.diagonal)*prod(x[i] for i,x in enumerate(B))**2//16**8
    for V,F0,cap in ss:
        if W>F(cap[1],10**11):continue
        P=prod(F0)*prod(v.m*v.m*v.v for v in V)
        if disc*P%(n*h**4):continue
        c['disc']+=1
        if any(ds[i-1]*(F(x+2*y,32*n*n*h*h)+sum(F(2*z.u**2*(z.r-2),z.m**2*(z.r+2)) for z in V if z.i==i))>4 for i,(x,y) in enumerate(zip(fourier_num(K,a),fourier_num(K,p)),1)):continue
        c['joint']+=1
        yield s,t,W,V,F0


def run():
    c=Counter()
    db=dbin()
    end=[]
    for (ds,o),rows in sorted(db.items()):
        K=Field(ds,o)
        for r in front(K,rows,c):
            for s,t,W,V,F0 in extra(ds,o,r,c):
                (w,n,h),axes,k,v,m,D,_=r
                assert ds==(8,12,24) and h==192 and n==1
                assert k==1 and w==(336,112,96,64) and v==(160,-40,32,-32)
                assert (s,t)==(F(7,24),F(7,16))
                a=K.adjugate(w)
                assert F(pn(K,a,K.mul(v,v)),n*h)==F(71,24)
                assert F(pn(K,a,K.orbit(v)[3]),n*h)-s==F(1,6)
                u,=V
                assert (u.i,u.v,u.X,u.Y)==(1,1,6,2)
                end.append((u.m,F0))
    print('Signed mixed lengths, fields and dimensions',len(db),sum(map(len,db.values())))
    print('Quotient rays through dimensions',*(c[k] for k in ('rays','TP','candidates','one','p')))
    print('Projection and discriminant',*(c[k] for k in (1,2,3,'disc','joint')))
    print('Last pairs and rational codegrees',sorted(end))
    assert sorted(end)==[(16,(6,48)),(96,(4,4))]
    assert all((466+6*l*l+80*l)%16 for l in range(16))


if __name__ == '__main__':
    run()
