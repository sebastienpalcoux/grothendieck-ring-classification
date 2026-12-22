"""Two rational ordinary lengths, neither four, with a quadratic pair."""
from pathlib import Path
from itertools import product
import json
from quarticlongordinary import pairs,shortlist,build,F
from quarticlongcuts import mat

def case(i,g,h,l,d,m=0,b=()):
    r=shortlist()[i]
    K=build(r)
    o=K.ordinary([(g,d)],[n if n>0 else (0,F(1,-n)) for n in (h,l)])
    if m>0:K.eq(o[0],F(2,m))
    if m<0:K.ge(F(2,-m),o[0])
    if b:
        for w,j,v in zip(K.B,b,r[5]):K.eq(w,F(j,v.m))
    return K

def eights():
    for x,y in product(range(-6,7,2),repeat=2):
        if 2*x*x+2*y*y+(4-x-y)**2<=120:yield x,y

def col(x,y,h=8):
    return [F(v,h)for v in (2,x,y,h-4-x-y)]

def thirtytwo(b):
    for x,y in eights():
        for a,c in product(range(-3,4),range(-4,5,2)):
            U=[F(1,2),F(a,2),F(c,4),1-F(2*a+c,4)]
            if sum(v*v for v in U[:-1])+U[-1]**2/2>2:continue
            p=32-16*b[0]-4*x-16*a
            q=32-8*b[1]-4*y-8*c
            if (p//4-q//2)%2 or (p+q+x+y)%4:continue
            if 2*(p*p+q*q)+(28-p-q)**2>2040:continue
            K=case(10,8,8,32,F(1,2),8,b)
            B,C=col(x,y),col(p,q,32)
            K.cross([(1,B),(1,C)])
            K.psd(mat(K.D,(2,K.A),(1,K.V)),[(B,F(1,4)),(C,F(1,4)),
                                            (U,F(1,2)),(K.c,F(1,4))])
            yield 'columns',K

def problems():
    for i,g in pairs:
        d=F(1,2) if g==8 else F(9,10)
        hh=((8,-36),(12,-16),(-16,-16)) if (i,g)==(10,8) else ((8,-12),(-12,-12))
        for h,l in hh:yield 'lengths',case(i,g,h,l,d)
    for h,l in ((8,16),(8,32),(12,12)):
        yield 'higher ray',case(10,8,h,l,F(8,9))
    for i,d in ((7,F(8,9)),(10,F(8,9)),(37,F(1,2))):
        K=case(i,8,8,8,d)
        if i!=7:K.ge(F(1,2),K.s)
        yield 'two eights',K
    for i,l in ((7,8),(10,32)):
        yield 'scale',case(i,8,8,l,F(1,2),-16)
    for b in ((1,1),(1,3),(2,2)):
        yield 'forty',case(10,40,8,8,F(9,10),0,b)
    for b in ((2,),(4,)):
        yield 'twelves',case(37,8,8,8,F(1,2),0,b)
    for b in ((1,5),(3,1)):
        yield 'weights',case(10,8,8,8,F(1,2),0,b)
    yield 'weight at 32',case(10,8,8,32,F(1,2),8,(2,2))
    for b in ((1,1),(1,3)):yield from thirtytwo(b)

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    counts={}
    for (name,K),c in zip(problems(),data,strict=True):
        assert K.verify(c),name
        counts[name]=counts.get(name,0)+1
    print('Two rational lengths without four',len(data),sorted(counts.items()))

if __name__=='__main__':run()
