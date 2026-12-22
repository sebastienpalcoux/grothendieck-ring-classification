"""An ordinary length four and one quadratic pair at conductor eight."""
from itertools import product
from pathlib import Path
import json
from quarticlongordinary import F, with4, shortlist, case4, build, four
from quarticlongcuts import mat

def base(i,z,h,delta,minimum=False):
    r=shortlist()[i]
    K,o=case4(r,z,8,h)
    if h==36:K.eq(o[2],F(1,36))
    if delta!=F(1,2):
        # Match the two masses when using a stronger ray inequality.
        Y=K.ordinary([(8,delta)],[4,h if h in (8,16,36) else (0,F(1,h))])
        for a,b in zip(Y,o):K.eq(a,b)
    if minimum:K.eq(o[0],F(1,4))
    A=[F(a,4)for a in (2,*z,-sum(z))]
    return K,o,A

def grid(K,z,h,G):
    # G is a column on the ordinary minus side, for one label or their sum.
    # Use H_0 on the four, the total and one other position fixed at three.
    A=[F(a,4)for a in (2,*z,-sum(z))]
    H=mat(K.D,(2,K.A),(1,K.V))
    if h==16:
        B=[m-2*c-a-u for m,c,a,u in zip(K.M,K.c,A,G)]
        K.cross([(1,A),(1,B)])
        K.psd(H,[(A,F(1,4)),(B,F(1,4)),(K.c,F(1,4)),(G,F(1,2))])
        separate(K,A,B,F(3,4))
    else:
        K.cross([(1,A),(2,G)])
        K.psd(H,[(A,F(1,4)),(G,F(1,2)),([m-a-u for m,a,u in zip(K.M,A,G)],F(5,4))])

def separate(K,A,B,r):
    H=mat(K.D,(2,K.A),(1,K.V))
    Z=[m-a for m,a in zip(K.M,A)]
    K.psd(H,[(A,F(1,4)),(Z,F(7,4)),([v-F(1,7)*u for v,u in zip(B,Z)],(r-F(1,7))/4)])

def diags(K):
    for a,v in product(range(-4,5),repeat=2):
        if 4+v<2*a:continue
        save=len(K.rows)
        K.eq(K.A[1][1],F(a,2));K.eq(K.V[1][1],F(v,2))
        yield 'diagonal',K
        del K.rows[save:]

def high16():
    for b in (2,4):
        for y in range(-20,21,4):
            if y*y+(12-y)**2>504:continue
            K,o,A=base(7,(0,),16,F(49,50))
            K.eq(K.B[0],F(b,8))
            B=[F(v,16)for v in (2,y,12-y)]
            K.cross([(1,A),(1,B)])
            separate(K,A,B,F(7,8))
            if (b,y)==(4,-4):yield from diags(K)
            else:yield 'high sixteen',K

def minimum(i,z,h):
    r=shortlist()[i]
    for vals in product(range(-7,8),repeat=len(z)):
        if sum(vals)%2:continue
        G=[F(1,2)]+[F(v,4)for v in vals]+[1-F(sum(vals),4)]
        norm=F(1,4)+sum(u*u/w.l for u,w in zip(G[1:],r[5]))+G[-1]**2/2
        if norm>2:continue
        K,o,A=base(i,z,h,F(1,2),True)
        grid(K,z,h,G)
        if (i,z,h,vals) in [(7,(0,),16,(4,)),(72,(0,),16,(4,)),
                             (72,(2,),16,(0,)),(7,(0,),36,(4,))]:
            for b in ([2,4] if i==7 else [1,2,3,4]):
                save=len(K.rows)
                K.eq(K.B[0],F(b,8))
                if h==36 and b==2:yield from diags(K)
                else:yield 'weight',K
                del K.rows[save:]
        else:yield 'column',K

eights=((7,(0,)),(7,(2,)),(13,(0,0)),(17,(0,0)),(40,(0,0)),(72,(0,)),(72,(2,)))

def problems():
    found=[]
    for i,g,z,H in with4:
        assert g==8
        if H==8:
            if (i,z) in eights:found.append((i,z))
            else:yield 'eight',base(i,z,8,F(8,9))[0]
            continue
        if H==36:
            yield 'twice square',base(i,z,72,F(8,9))[0]
        for h in ((16,) if H==16 else (36,144)):
            if (i,z,h)==(7,(0,),16):yield from high16()
            else:yield 'higher ray',base(i,z,h,F(49,50))[0]
            K,o,A=base(i,z,h,F(1,2))
            K.ge(F(1,8),o[0])
            yield 'large scale',K
            if h==16 or (i,z,h) in [(7,(0,),36),(7,(2,),36),(7,(0,),144),(17,(0,0),36)]:
                yield from minimum(i,z,h)
            else:yield 'small scale',base(i,z,h,F(1,2),True)[0]
    assert tuple(found)==eights

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    counts={}
    for (name,K),c in zip(problems(),data,strict=True):
        assert K.verify(c),name
        counts[name]=counts.get(name,0)+1
    print('An ordinary four at five and eight',len(data),sorted(counts.items()))

if __name__=='__main__':run()
