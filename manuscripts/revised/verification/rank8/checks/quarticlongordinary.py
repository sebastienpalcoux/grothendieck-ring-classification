"""Ordinary orbits accompanying a long signed pair at eight."""
from pathlib import Path
import json
from itertools import combinations_with_replacement,product
from math import gcd
from quarticlongcuts import F,Pair,rad
from quarticlongresidue import build,remaining,shortlist,four
from quartic_field import ONE,Field,minus,rays,scale,galois_units,fourier_num

axes=((5,F(4,5)),(8,F(1,2)),(40,F(9,10)))
lo=(0,F(1,8))

def quarticq(ds,N):
    K=Field(tuple(sorted(ds)))
    for w,n in rays(K,N,N,N):
        a=K.adjugate(w)
        if len(set(K.orbit(w)))<4:continue
        if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):continue
        units=galois_units(K,w,a,n)
        if any(K.mul(minus(u,ONE),K.adjugate(minus(u,ONE)))[0]//16%2 for u in units):continue
        lo=max(1,a[0]//(4*n)+1)
        for h in range(lo,N+1):
            if K.sign(minus(scale(ONE,N),scale(w,h)))<=0:break
            if n*h**4%K.disc:continue
            t=1-F(a[0],4*n*h)
            if t<F(1,5) or t>F(19,25):continue
            f=tuple(F(j,32*n*n*h*h) for j in fourier_num(K,a))
            if any(g*v>gcd(g,2) for g,v in zip(K.ds,f)):continue
            yield h,n,w,t,f

def insert(K,s,values):
    K.eq(K.s,s)
    for m,v in zip(K.axes,values):
        vecs=[(K.P[m],1)]
        K.norm(F(gcd(m,2),m)-v,vecs)
        lam=2 if m==5 else 1
        for sig in ([1] if lam==2 else [1,-1]):
            S=[(a+sig*b,e) for a,b,c,e in K.cols[m]]
            K.norm(F(4,m)-2*lam*v,S+[(K.P[m],F(1,2*lam))])
            for j in (1,-1):
                K.norm(F(2,m)-j*rad(m)*S[0][0]-lam*v,[(K.P[m],F(1,lam))])

def fours(r):
    p=r[2]
    if len(r[5])==1:
        for z in (-2,0,2):yield (z,)
        return
    m,n=p
    for x,y in product(range(-3,4),repeat=2):
        if (x+y)%2 or 2*(x*x+y*y)+(x+y)**2>24:continue
        if x%2 and (m&-m)!=(n&-n):continue
        yield x,y

def case4(r,z,g,h):
    K=build(r)
    four(K,z)
    v=next(x for x in axes if x[0]==g)
    o=K.ordinary([v],[4,h if h==8 or h==16 else (0,F(1,h))])
    if h==8 or h==16:
        K.norm(1+2*K.t+K.Q,[(F(1,2),F(1,4)),(F(2,h),F(1,4)),(F(3,2)-F(2,h),F(3,2))])
    return K,o

def problems():
    qs=list(quarticq((5,8,40),1000))
    assert [(h,n,s)for h,n,w,s,vals in qs]==[(12,100,F(2,3)),(14,100,F(5,7)),(16,100,F(3,4))]
    assert not list(quarticq((5,8,40),80))
    for i,r in enumerate(shortlist()):
        if not remaining(r):continue
        K=build(r)
        o=K.ordinary(trans=True)
        K.ge(F(1,1000 if i==10 else 80),o[0])
        yield ('quartic',i),K
        if i==10:
            assert r[2]==(8,16)
            for h,n,w,s,vals in qs:
                K=build(r);insert(K,s,vals)
                yield ('small',i,h),K
        for x,y in combinations_with_replacement(axes,2):
            K=build(r);K.ordinary((x,y))
            yield ('two pairs',i,x[0],y[0]),K
        K=build(r);K.ordinary([], [lo]*4)
        yield ('rational',i),K
        for x in axes:
            g=x[0]
            K=build(r);K.ordinary([x],[lo,lo])
            yield ('pair',i,g),K
            K=build(r);K.ordinary([x],[4,lo if g!=40 else (0,F(1,16))])
            yield ('four',i,g),K

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    data=iter(json.loads(Path(__file__).with_suffix('.json').read_text()))
    counts={}
    unproved=[]
    def test(key,K):
        rec=next(data)
        if rec is None:return True
        assert K.verify(rec),key
        counts[key[0]]=counts.get(key[0],0)+1
        return False
    for key,K in problems():
        if test(key,K):unproved.append(key)
    tails=[]
    for key in unproved:
        if key[0]!='four':continue
        _,i,g=key
        r=shortlist()[i]
        for u in fours(r):
            K=build(r);four(K,u)
            x=next(x for x in axes if x[0]==g)
            K.ordinary([x],[4,lo if g!=40 else (0,F(1,16))])
            if not test(('four column',i,g,u),K):continue
            for h in ((8,16,36) if g!=40 else (16,36)):
                K,Y=case4(r,u,g,h)
                if test(('last',i,g,u,h),K):tails.append((i,g,u,h))
    assert next(data,False) is False
    assert all(z[0] in ('rational','pair','four')for z in unproved)
    assert tuple(z[1] for z in unproved if z[0]=='rational')==rational
    assert tuple(z[1:] for z in unproved if z[0]=='pair')==pairs
    assert tuple(tails)==with4
    print('Ordinary supplement at five and eight',sum(counts.values()),sorted(counts.items()))
    print('Signed indices, rational ordinary lengths',rational)
    print('Signed indices and conductor, one pair without four',pairs)
    print('With four, signed indices, conductor, entries and bound',with4)

rational=(1,7,10,13,17,20,25,36,37,40,59,69,72,77)
pairs=((7,8),(10,8),(10,40),(37,8))
with4=tuple((i,8,z,h) for i,values,limits in (
    (1,((0,0),),(8,)), (7,((0,),(2,)),(8,16,36)),
    (13,((0,0),),(8,16,36)), (17,((0,0),),(8,16,36)),
    (25,((0,0),(1,-1)),(8,)), (40,((0,0),),(8,)),
    (72,((0,),(2,)),(8,16)), (77,((2,),),(8,)))
    for z in values for h in limits)

if __name__=='__main__':run()
