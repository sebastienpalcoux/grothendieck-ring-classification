"""A difference vector on one disjoint support at conductor 120."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
import octmultiflat
import octmultisplit
from octmultimatchangle import by_level
from octmultifivepairbound import bound, lists, sign, upper_energy, EPS
from octmultieightangle import divided
from octmultimirrorbound import profile

SCALE=10**8

@lru_cache(None)
def rays(l,d,level):
    three=((1,1),(Q(-1,3),1),(0,Q(-1,2))) if d%3 else ((1,0),(-1,0),(0,Q(3,2)),(0,Q(-3,2)))
    five=(1,-1) if d%5==0 else (1,Q(-1,5))
    ans=set()
    for (x,y,h),(j,k),s,w in product(level,three,five,(1,Q(-1,7))):
        p=x*j*s*w
        q=(-1 if d==5 else 2*sign(l,5))*y*j*s*w
        z=(-1 if d in (5,8) else 1)*x*k*s*w
        ans.add((p,q,z,h,j,k,s))
    return tuple(ans)

def lower(pro,args):
    x,y,t,*r=args[:10]
    u,v=args[10:12]
    w2,a2,b2,c2,d2,e2=args[12:18]
    w4,a4,c4,d4,e4=args[18:23]
    w5,a5=args[23:]
    assert min(u,v)>=0 and min(w2,w4,w5)>0
    val=x+y+t+sum(2*q-q*q for q in r)-w2-(w4+w5)/2
    for l,d,mass,level in by_level(pro):
        assert mass>=0
        a=x-sum(q*q*sign(l,g)for g,q in enumerate(r,1))-(u+v if l==2 else 0)
        b=y+sum(2*q*sign(l,g)for g,q in enumerate(r,1))
        terms=[]
        for p,q,z,h,j,k,s in rays(l,d,tuple(level)):
            f=a*p+b*q+t*z
            g=0
            if l in (2,4,5):
                if l==2:
                    J=c2*j+d2*k+e2*s
                    L,w,r0=a2+b2*h+J,w2,u-v
                    g=h*J
                elif l==4:
                    L,w,r0=a4+c4*j+d4*k+e4*s,w4,2*u
                else:
                    L,w,r0=a5,w5,2*v
                g-=(r0*r0*p*p/d+L*L)/(4*w)
                f+=r0*p*L/(2*w)
            terms.append(divided(f,d)+g)
        val+=mass*min(terms)
    return val/8

def check(a):
    assert len(a)==45 and all(abs(q)<=SCALE*10**6 for q in a)
    pro=tuple(Q(x,256)for x in a[:17])
    x0,y0,lo,*args=(Q(x,SCALE)for x in a[17:])
    assert Q(94,1000)<=lo<Q(1,7)
    assert bound(list(lists(pro)),(),(),x0,y0,1)>lo+EPS
    h=args[2]
    c=lower(pro,args)-max(upper_energy(t)+h*t for t in (lo,Q(1,7)))

    assert c>EPS
    return tuple(a[:17])


def verify(projections, original, mask, out, bits):
    if not __debug__:
        raise SystemExit("Assertions are required")
    rows=Path(__file__).with_suffix('.txt').read_text().splitlines()
    removed={check(list(map(int,s.split()))) for s in rows}
    assert len(removed)==7
    table=[tuple(map(int,s.split())) for s in projections.read_text().splitlines()]
    data=original.read_bytes()
    flags=mask.read_bytes()
    assert len(data)==14*len(flags)==14*11920
    counts=Counter()
    kept,signs=bytearray(),bytearray()
    for i,f in enumerate(flags):
        assert f in (1,3)
        a=data[14*i:14*i+14]
        index=int.from_bytes(a[:2],'little')-1
        assert 0<=index<len(table)
        if profile(table[index]) in removed:
            counts[f]+=1
            f-=1
        if f:
            kept.extend(a)
            signs.append(f)
    assert counts == {3: 1440, 1: 840}
    assert Counter(signs) == {1: 7948, 2: 1440, 3: 1692}
    assert len(signs) == 11080
    out.write_bytes(kept)
    bits.write_bytes(signs)


@lru_cache(maxsize=1)
def _data():
    folder=TemporaryDirectory()
    d=Path(folder.name)
    out,mask=d/'difference.bin',d/'difference.mask'
    verify(octmultisplit.projection(), octmultiflat.records(),
           octmultiflat.supports(), out, mask)
    return folder,out,mask


def records(j=0):
    assert j==0
    return _data()[1]


def supports(j=0):
    assert j==0
    return _data()[2]


def run():
    import octmultisevenrows
    import octmultipairjoint
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultisevenrows.records(),
                  octmultipairjoint.records(), records()
                  ) == (145598, 1766, 279, 185)
    print("Conductor 120. The difference vector leaves at most 11080 lifts for the disjoint pair.")


if __name__ == "__main__":
    run()
