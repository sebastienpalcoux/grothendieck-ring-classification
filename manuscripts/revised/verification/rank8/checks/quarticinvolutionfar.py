"""One moving quadratic field beside a large signed supplementary length.

The separate bound on a rational length only uses the short pair,
intervals for the two first moments and small constant matrices.
"""
from collections import Counter
from itertools import product
from math import gcd, isqrt, lcm
from quarticfarpair import (AMIN,BASE,HIGH,LOW,R,Fr,Pair,axes,axis,
    choices,eps,err,group,integer_indicators,mass,norms,pair_indicators,
    rationals,sf,small,up)
import quarticfarplaces


def rational():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    c=Counter()
    rows=[]
    err=Fr(9,1000)
    for r in range(4,26):
        for block in integer_indicators(r,1):
            assert 1000*(1+block.c)<578*r
    for g in axes():
        if g>=100:continue
        for p in group(5,g,False):
            if 10*p.u<3*p.m:continue
            a=mass(p)
            delta2=a*a*p.V/(p.V+4)
            for r in range(4,26):
                hi=1-a-Fr(1,r)
                lo=hi-Fr(1,100000)
                if hi<Fr(38,100) or lo>Fr(448,1000):continue
                if g==5 and (lo-Fr(1,10**8))**2+2*delta2>Fr(1,5):continue
                c['mass']+=1
                for block in integer_indicators(r,1):
                    k=block.c
                    for f in pair_indicators(p,1):
                        b=Fr(f.c,p.m)
                        Q=1-b-Fr(k,r)
                        upper=min(Q+err,Fr(448,1000),Fr(895,1000)-lo)
                        if upper<Q-err or upper+2*hi<Fr(1275,1000):continue
                        if upper<2*(lo**2+2*a*a+Fr(4,r*r))-1:continue
                        c['indicator']+=1
                        if 2*b*b+Fr(4*k*k,r*r)+max(0,Q-err)**2>1:continue
                        if 2*(2*a+b)**2+Fr(4*(2+k)**2,r*r)>4-Fr(275,1000)**2:continue
                        c['constant']+=1
                        assert g*p.Y%p.n==0
                        if (g*p.Y//p.n+abs(f.y))**2>2*p.m*p.m:continue
                        rows.append((p.g,p.m,p.V,r,k,f.c,f.y))
    print('Large rational singleton, mass and moment tests',c['mass'],c['indicator'],c['constant'])
    assert set(rows)=={(8,22,196,10,4,4,0),(8,20,196,16,6,4,0),
                       (8,68,1152,14,6,8,0),(12,36,192,6,2,8,0)}
    for row in rows:
        if row[1] in (20,68):check(row)


def psd(a,b,c,d,e,f):
    return min(a,b,c,a*b-d*d,a*c-e*e,b*c-f*f,a*b*c+2*d*e*f-a*f*f-b*e*e-c*d*d)>=0


def check(c):
    g,m,V,h,k,C,_=c
    u=isqrt((V+4)//(2 if g==8 and V==196 else 1))
    L=lcm(m,h,2); t=L-L//h-u*(L//m); Q=L-k*(L//h)-C*(L//m)
    def up(a):return (a+99999)//100000
    da=up(4*L);db=up(3600*L);dh=up(900*L);dz=up(1804*L)
    def components(i,j0,d):
        for a in range(-L,L+1,L//h):
            for b in range(-2*L,2*L+1,2*L//m):
                for j in range(-2*L,2*L+1,L//gcd(h,m)):
                    p=L-2*i-a-j
                    q=2*L-2*j0-b-j
                    if 2*(a*a+p*p+i*i)+j*j>2*L*L:continue
                    if 2*(j*j+q*q+j0*j0)+b*b>4*L*L:continue
                    l=L-p-q
                    y=max(0,abs(l)-d)
                    if 2*(y*y+p*p)+q*q>2*L*L:continue
                    yield a,b,j,p,q,l
    A=list(components(2*L//h,2*u*(L//m),da))
    B=list(components(2*k*(L//h),2*C*(L//m),db))
    print(c,'A,B',len(A),len(B),flush=True)
    cnt=0
    for (a,b,j,p,q,l),(v,w,i,x,y,z) in product(A,B):
        r=L//2+z+2*l+db
        if (Q+2*t-L+dh)*r<(L-dz)**2:continue
        if not psd(L+v-2*a,2*L+w-2*b,L+z-2*l+db+2*da,i-2*j,x-2*p,y-2*q):continue
        if not psd(L//2+v+2*a,2*b+w,r,i+2*j-L,x+2*p-L//2,y+2*q-L):continue
        cnt+=1
    assert cnt==0


def classes(d,g):
    if d==8 and 2 in norms(g) and 2 in norms(axis(d,g)):
        return (1,2)
    return (1,)


def pairs(d,g):
    N=classes(d,g)
    for r,s,a in rationals(d):
        ns=tuple(n for n in norms(g) if r==s or sf(g*n*r*s) in N)
        if ns:yield (r,s),a,ns
    for h in (d,g,axis(d,g)):
        if h>2000:continue
        for p in group(d,h,False):
            x=600-p.m*p.n*p.u
            if x<0 or p.m**2*p.Y**2*h>x*x:continue
            ns=tuple(n for n in norms(g) if sf(h*p.n*g*n) in N)
            if ns:yield p,mass(p),ns


def retained(d,g):
    Z=up(Fr(2,g))+err
    T=up(Fr(4,d))+eps
    for p,a,ns in pairs(d,g):
        pair=isinstance(p,Pair)
        z=1-a
        lower=Fr(LOW[d],1000)
        upper=min(Fr(HIGH[d],1000),z-Fr(AMIN[d],1000))
        v=Fr(gcd(g,4),2*g)
        w=Fr(gcd(d,4),d)
        if pair:
            delta2=a*a*p.V/(4+p.V)
            if p.g==d:upper=min(upper,up(w-2*delta2)+Fr(1,10**8))
            if p.g==g:v-=delta2
        lower=max(lower,z-up(v)-small)
        if upper<lower:continue
        if not pair and p[0]!=p[1]:
            r,s=p
            if 2-T-Z>Fr(1,2)+Fr(1,s)+up(Fr(8,s)):continue
        for G in choices(p):
            b=sum(Fr(i.c,i.m) for i in G)
            if a+b<2-T-Z or 1000*(2*a+b)<BASE[d]:continue
            cap=T
            Qhi=up(w)+eps
            if pair:
                y=G[0].y
                e=p.g*p.Y//p.n
                if (e+abs(y))**2>2*p.m*p.m:continue
                if p.g==d:
                    Qhi=min(Qhi,up(w-Fr(2*y*y,d*p.m*p.m))+eps)
                    cap=up(Fr(4,d)-Fr(2*(e-y)**2,d*p.m*p.m))+eps
            if a+b<2-cap-Z or upper+cap<1:continue
            Qhi=min(Qhi,cap-lower)
            base=sum(Fr(4*i.a*i.a,i.m*i.m*i.l) for i in G)
            t=max(lower,min(upper,2*z/3))
            Qlo=max(0,1-2*upper,2*lower-1,2*(base+t*t+2*(z-t)**2)-1)
            if Qlo>Qhi:continue
            B=sum(Fr(4*i.c*i.c,i.m*i.m*i.l) for i in G)
            C=sum(Fr(4*(2*i.a+i.c)**2,i.m*i.m*i.l) for i in G)
            if Qlo**2+B+2*max(0,1-b-Qhi)**2>1:continue
            if C+2*max(0,2*(z-upper)+1-b-Qhi)**2>4:continue
            yield p,a,ns,G,lower,upper,Qlo,Qhi,cap


def refine(d,g):
    for p,a,ns,G,l,h,L,H,cap in retained(d,g):
        if isinstance(p,Pair):
            if p.g==g:
                u=g*p.Y//p.n
                v=G[0].y
                b=Fr(G[0].c,p.m)
                if 2-a-b>cap+err+up(Fr(2,g)-Fr((u-v)**2,g*p.m**2)):continue
        elif set(p)&{5,7} or p==(6,6) and G[0].c==4:continue
        yield p,a,ns,G,l,h,L,H,cap


def run():
    if not __debug__:raise SystemExit("Enable assertions")
    rational()
    others=[]
    for d in (5,8,12):
        for g in axes():
            if g>105 or g in (5,8,12):continue
            for p,a,ns,G,*_ in retained(d,g):
                if p==(5,10):
                    assert (d,g)==(5,24)
                    others.append((d,g,'five'))
                else:
                    assert len(G)==1 and G[0].m==6 and G[0].c==4
                    assert p==(6,6) or p==Pair(8,2,2,1,4,6)
                    others.append((d,g,'sixes' if p==(6,6) else 'quadratic'))
    print('Other conductors',sorted(others),flush=True)
    assert len(others)==10

    tests=[(5,8),(8,5),(5,12),(8,12),(12,5),(12,8)]
    counts=[]
    for d,g in tests:
        rows=list(refine(d,g))
        orig=list(quarticfarplaces.refine(d,g))
        extra=[r for r in rows if r not in orig]
        assert len(rows)==len(orig)+len(extra) and all(r in rows for r in orig)
        if (d,g)==(5,8):
            r,=extra
            assert r[0]==Pair(40,10,2,3,36,10)
            assert r[3][0].cost>=8*R and r[6]>0
        elif (d,g)==(8,12):
            r,=extra
            p=r[0]
            assert p==Pair(24,3,2,1,8,6)
            assert p.n*p.m*p.m%p.g
        else:
            assert not extra
        counts.append((d,g,len(orig),len(extra)))
    print("Two short positions, previous rows and additions",counts)


if __name__=='__main__':
    run()
