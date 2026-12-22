"""Three ordinary eights. Exact affine certificates."""
from collections import Counter
from itertools import product, combinations_with_replacement as multisets
from pathlib import Path
import json
from quarticlongrational import make
from quarticlongresidue import shortlist
from quarticlongcuts import mat,F

def model(i,B=None,h=-16):
    return make(i,(8,8,8,h),B)[0]

def extra(i):
    K=model(i)
    for sig in (-1,1):
        col=[(x+sig*y,z,r) for x,y,z,r in K.cols[8]]
        x,z,r=col[-1]
        assert r==F(1,2)
        K.psd([[F(1,2),0],[0,F(1,4)]],
              [([x,z],r) for x,z,r in col]+[([x,z],r),([K.P[8],0],F(1,2))])
    return K

def cols(i):
    s=shortlist()[i][2][1]
    for x,y in product(range(-6,7,2),repeat=2):
        if s*y%16:continue
        z=(4-x-y)//2
        if 4+x*x+y*y+2*z*z<=64:yield x,y,z

def agree(i,v,u):
    return all((x-y)%d==0 for x,y,d in zip(v,u,(4,4,4 if i==13 else 2)))

def triples(i,B):
    r=shortlist()[i]
    q=r[8]
    for T in multisets(cols(i),3):
        if any(not agree(i,T[0],u) for u in T[1:]):continue
        # x_i/h_i,y_i/h_i at the final position
        for j,(b,n) in enumerate(zip(r[5],B)):
            v=F(n,b.m)
            y=1-4*v-sum(F(t[j],8) for t in T)
            if b.m*y%2:break
            if 4*v*v+y*y+sum(F(t[j],8)**2 for t in T)>1-2*F(b.c,b.m)**2/(1-q):
                break
        else:yield T

def apply(i,B,T,a=None,b=None,c=None,h=-16):
    K=model(i,B,h)
    v=[[F(x,8) for x in (2,x,y,2*z)] for x,y,z in T]
    K.cross([(1,x) for x in v])
    w=[x-sum(u[j] for u in v) for j,x in enumerate(K.M)]
    K.psd(mat(K.D,(2,K.A),(1,K.V)),
          [(u,F(1,4)) for u in v]+[(w,F(5,4))])
    if a is not None:
        K.eq(K.A[1][1],F(a,8))
        K.eq(K.A[1][2],F(b,8))
        if c is not None:K.eq(K.A[2][2],F(c,K.data[2][1]))
    return K

def done(i,T):
    return all(z==1 for x,y,z in T) and (i!=10 or T.count(T[0])==3)

def grid(test,i,B):
    s=shortlist()[i][2][1]
    for T in triples(i,B):
        if done(i,T):continue
        if not test('three columns',apply(i,B,T)):continue
        for u in cols(i):
            if not agree(i,T[0],u):continue
            a,b,z=u
            if not test('two entries',apply(i,B,T,a,b)):continue
            for c in range(-s,s+1,2):
                if (s-4-s*b//8-c-2*z)%4:continue
                assert not test('one entry',apply(i,B,T,a,b,c)),(i,B,T,a,b,c)

def last17(test,B):
    i=17
    for T in triples(i,B):
        if not done(i,T):continue
        if not test('large fourth',apply(i,B,T,h=-72)):continue
        for u in cols(i):
            if not agree(i,T[0],u):continue
            a,b,z=u
            assert not test('large two',apply(i,B,T,a,b,h=-72)),(i,B,T,a,b)

def check(test):
    for i,h in [(13,-64),(40,-32),(72,-32)]:
        assert not test('bound',model(i,h=h))
    for i in (7,10,13,17,72):
        assert not test('mode',extra(i)),i
    assert not test('traces',model(40,(3,3),16))
    for k in (2,4):assert not test('traces',model(69,(k,)))
    ok={10:[(1,1),(1,3)],13:[(1,1),(1,3),(1,5),(1,7)],
        17:[(1,1),(1,3),(1,5),(1,7)]}
    for i in (10,13,17):
        s=shortlist()[i][2][1]
        for u,v in product(range(1,4,2),range(1,s//2,2)):
            if F(u,8)+F(v,s)>=F(7,16):continue
            B=u,v
            if B not in ok[i]:assert not test('traces',model(i,B)),(i,B)
        for B in ok[i]:
            grid(test,i,B)
            if i==17:last17(test,B)

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    path=Path(__file__).with_suffix('.json')
    data=iter(json.loads(path.read_text()))
    counts=Counter()
    def test(name,K):
        c=next(data)
        if c is None:return True
        assert K.verify(c),name
        counts[name]+=1
        return False
    check(test)
    assert next(data,False) is False
    print('Three ordinary eights',sum(counts.values()),sorted(counts.items()))
if __name__=='__main__':run()
