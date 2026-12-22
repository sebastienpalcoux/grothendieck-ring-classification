"""Dyadic residue test at (5,8), for either degree of E."""
from functools import partial, cache
from itertools import product
from math import isqrt
from pathlib import Path
import json
import quarticlong60
from quarticlongcuts import F, Cone, Pair, mat
from quarticbounded import Block

# Positions in the short list of quarticlong60.first, starting at zero.
keep=(0,1,5,7,8,15,16,88,89,90,91,93,94,95,96,98,99,100,102,103,
      104,105,107,108,109,110,112,113,114,116,117,121,124,126,130,
      131,191,192,193,195,196,198,200,201,213,214,219,220,236,284,
      301,397,477,611,613,615,617,619,620,622,642,643,646,647,650,
      651,652,653,654,656,657,658,660,661,662,663,664,666)
axes=((5,F(1,5)),(8,F(1,2)),(40,F(9,10)))

def start():
    assert quarticlong60.Cone is Cone
    quarticlong60.Cone=partial(Cone,moving=2)
    try:yield from quarticlong60.first(5,8)
    finally:quarticlong60.Cone=Cone

def matS(M,G):
    return [[M[i][j] for j in G] for i in G]

def build(r):
    K=Cone(r,moving=2)
    D,A,V=K.D,K.A,K.V
    I=[j for j,b in enumerate(r[5],1)
       if b.m%3 and not (isinstance(b.p,Pair) and b.p.n%3==0)]
    # Project S and the second rotation onto the signed induction groups.
    S=[x+y for x,y in zip(D+A,A+D)]
    K.psd(S,[(a+v,f[i]) for i,(a,v,f) in enumerate(zip(A,V,D))])
    if I:
        c=[K.c[j] for j in I]
        m=[K.M[j]-2*K.c[j] for j in I]
        K.psd(matS(mat(D,(2,A),(1,V)),I),[(c,F(1,4)),(m,1)])
    return K

def four(K,z):
    # Single ordinary four. Also project off its fixed signed image.
    D,A,V=K.D,K.A,K.V
    c=[F(x,4) for x in (2,*z,-sum(z))]
    K.cross([(1,c)])
    m=[x-y for x,y in zip(K.M,c)]
    K.psd(mat(D,(1,V),(2,A)),[(c,F(1,4)),(m,F(7,4))])
    v=[c[i]/D[i][i] for i in range(len(D))]
    h=1-sum(a*b for a,b in zip(v,c))
    assert h>=0
    b=[a-sum(y*w for y,w in zip(row,v)) for X in (A,V) for row,a in zip(X,c)]
    S=[x+y for x,y in zip(D+A,A+D)]
    if not h:
        for v in b:K.eq(v)
        return c
    K.psd(S,[(row+ve,f[i]) for i,(row,ve,f) in enumerate(zip(A,V,D))]+[(b,h)])
    return c

def splits(r):
    d,g,p,a,ns,(G,),*z=r
    m=p[0]
    for c in range(-isqrt(8*m),isqrt(8*m)+1):
        if c%2 or c*c+(G.c-c)**2>8*m:continue
        Y=tuple(Block(m,m,1,1,k,0,k*k*10**9//m) for k in (c,G.c-c))
        row=(d,g,p,a,(2,),Y,*z)
        K=build(row)
        K.block([0,1,0,1])
        yield K

def nine(r):
    i=r[2].index(9)+1
    def base():
        K=build(r)
        K.cross([(1,K.A[i])])
        return K
    lo=(0,F(1,12))
    for P in axes:
        for H in [(4,9),(8,9),(9,lo)]:
            K=base();K.ordinary([P],H)
            if 4 in H:K.ge(1+K.Q+2*K.t,F(16,7))
            yield 'nine pair',K
    for j in range(4):
        K=base();K.ordinary([],[8]*j+[9]+[lo]*(3-j))
        yield 'nine without four',K
    K=base();K.ordinary([],[4,9]+[(0,F(1,16))]*2)
    yield 'nine and four',K
    for z in ([-2,0,2] if r[2]==(9,16) else [None]):
        K=base();K.ordinary([],[4,8,9,(0,F(1,72))])
        if z is not None:
            c=four(K,(0,z))
            K.cross([(1,c),(1,K.A[i])])
        yield 'nine and eight',K

def omit(p):
    if isinstance(p,Pair):return p.m%4==2
    return p[0]==p[1] and p[0]%4==2

def rotation(r):
    p,G=r[2],r[5]
    return len(G)==2 and 9 not in p and 6 not in p and (sum(p)-2*(G[0].c-G[1].c))%8

def short_six(r):
    # The short signed pair 6(2±sqrt(2)) splits off with mass 1/3.
    # Keep its matching ordinary group and use its full signed column.
    def base():
        K=build(r)
        K.block([0,1,0])
        K.cross([(2,K.A[1])])
        return K
    K=base()
    K.ge(K.s,F(1,2))
    yield 'short six mass',K
    for P in axes:
        for i in (0,1):
            # Mode zero stands for the other group of size two, for
            # which only the constant cost (twice mass squared) is used.
            K=base()
            o=K.ordinary([P,(0,1)])
            K.eq(o[i],F(1,3))
            yield 'short six pair',K

def sortrows(r):
    p=r[2]
    if omit(p):
        if isinstance(p,Pair) and p.g==8:
            b,=r[5]
            assert p.n==2
            if b.a==b.c:
                assert p==Pair(8,2,2,1,4,6) and b.y==0
                yield from short_six(r)
        if isinstance(p,Pair) and p.g==5:
            K=build(r);K.block([0,0,1])
            yield 'unramified',K
        return
    if not isinstance(p,Pair) and p[0]==p[1] and p[0]%8==0:
        assert p[0] in (8,16)
        if p[0]==16:
            for K in splits(r):yield 'divided group',K
    for z in product([0,1],repeat=len(r[5])+1):
        if not any(z):continue
        if p==(6,12) and z==(1,0,1):continue
        if not isinstance(p,Pair) and 9 in p and z==(int(p[0]==9),int(p[1]==9),0):continue
        if p==Pair(8,1,6,2,32,16) and z==(0,1):
            assert r[4]==(1,)
            continue
        K=build(r);K.block([0,*z])
        yield 'residue',K
    if p==(6,12):
        assert [b.c for b in r[5]]==[2,2]
        for P in axes:
            K=build(r);K.block([0,1,0,1])
            o=K.ordinary([P],[(0,F(1,6))]*2)
            K.ge(o[0],F(3,4)-K.t)
            yield 'six',K
    if not isinstance(p,Pair) and 9 in p:yield from nine(r)

def remaining(r):
    p=r[2]
    return not (omit(p) or rotation(r) or
                not isinstance(p,Pair) and (6 in p or 9 in p))

@cache
def shortlist():
    return tuple(r for j,(r,K) in enumerate(start()) if j in keep)

def problems():
    L=[]
    for j,(r,K) in enumerate(start()):
        if j not in keep:yield 'short',K
        else:L.append(r)
    assert j+1==667 and len(L)==78
    for r in L:yield from sortrows(r)
    assert sum(remaining(r) for r in L)==40

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    counts={}
    for (name,K),c in zip(problems(),data,strict=True):
        assert K.verify(c),name
        counts[name]=counts.get(name,0)+1
    print('Common residue at five and eight',len(data),sorted(counts.items()))

if __name__=='__main__':run()
