"""Independent search of the static frames and their positive orientations.
Coordinates in a quadratic block use (X+Y sqrt(discriminant))/2.
The comparison canonicalizes ALL independent conjugations, including
conjugations on earlier rows, as well as allowed column transformations.
"""
import sys
from pathlib import Path
from fractions import Fraction as Q
from itertools import product,permutations
from collections import Counter,defaultdict
from functools import cache
from math import gcd,prod,isqrt,lcm
if not __debug__:raise RuntimeError("Assertions required")
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pair_end as pe
import pair_sweep as sw
import one,repeat
import q_static as qs
old=one.old
I=range(7)
dot=pe.dot
def fundamental(d):
    return d if d%4==1 else 4*d
def flatten(sp,fr):
    U=[]
    for (f,d),L in zip(sp,fr):
        if d and d%4!=1:
            x,y=L
            U.extend((tuple(2*q for q in x),y))
        else:U.extend(L)
    return tuple(U)
@cache
def parity(sp):
    ret=[]
    for f,d in sp:
        ret.append(0)
        if d:ret.append(d)
    return tuple(ret)
def normkey(col):
    return tuple(-x for x in col) if next((x for x in col if x),0)<0 else col
def key(sp,U,sg=True):
    choices=[]
    for signs in product(*[(-1,1) if d else (1,) for d in parity(sp)]):
        rows=[r if i==1 else tuple(-x for x in r) for r,i in zip(U,signs)]
        cols=list(zip(*rows))[1:]
        choices.append(tuple(sorted(normkey(x) for x in cols)) if sg else tuple(sorted(cols)))
    return min(choices)
@cache
def generate(sp):
    if not sp:return {():()}
    f,d=sp[-1]
    out={}
    for A in generate(sp[:-1]).values():
        if not d:
            for x in pe.sphere(A,f,1):
                U=A+(x,)
                name=key(sp,U)
                out.setdefault(name,U)
            continue
        c=fundamental(d)
        if 2*f%abs(c):continue
        # Independent real and imaginary rows. Compress equal X columns
        # only after taking the orbit under the previous row symmetries.
        seen=set()
        for x in pe.sphere(A,2*f,2):
            probe=key(sp[:-1]+((f,0),),A+(x,))
            if probe in seen:continue
            seen.add(probe)
            for y in pe.sphere(A+(x,),2*f//abs(c),0):
                if any((a-c*b)%2 for a,b in zip(x,y)):continue
                U=A+(x,y)
                out.setdefault(key(sp,U),U)
    return out
def geometry(sp,U):
    # Cofactor vector fixes the direction without a row-reduction choice.
    u=[r[1:] for r in U]
    v=(0,)+tuple((-1)**j*pe.det([a[:j]+a[j+1:] for a in u]) for j in range(6))
    w=pe.primitive(v)
    assert all(not dot(x,w) for x in U)
    pr=tuple(int(j==0)-sum(Q(x[0]*x[j],dot(x,x)) for x in U) for j in I)
    s=pr[0]
    H=tuple(x/s for x in pr)
    assert H[0]==1 and s*dot(H,H)==1 and not dot(w,H)
    return H,w,s
def orientations(sp,U):
    h,v,s=geometry(sp,U)
    if any(not y and (not x or x%1) for x,y in zip(h,v)):return
    for e in (1,-1):
        eta=[1 if t>0 else -1 for t in (e*y if y else x for x,y in zip(h,v))]
        H=tuple(t*x for t,x in zip(eta,h))
        V=tuple(abs(y) for y in v)
        A=tuple(tuple(t*x for t,x in zip(eta,r)) for r in U)
        cols=list(zip(*A,H,V))
        assert len(set(cols))==7
        duality=[-1 if d<0 else 1 for d in parity(sp)]+[1,1]
        try:
            du=tuple(cols.index(tuple(x*p for p,x in zip(duality,r))) for r in cols)
        except ValueError:continue
        assert du[0]==0 and all(du[du[k]]==k for k in I)
        yield A,H,V,s,du
def ref_orients(sp,fr):
    w,=old.uv(fr)
    s,h=old.baseh(sp,fr)
    raw=old.duals(sp,fr,(w,),h)
    if not raw:return
    for E,V in old.orient_finite(h,w):
        if any(E[i]*E[l]!=raw[1][i] for i,l in enumerate(raw[0])):continue
        U=tuple(tuple(t*x for t,x in zip(E,r)) for r in flatten(sp,fr))
        yield U,old.interp(E,h),old.interp(E,V),s,raw[0]
def orientkey(sp,U,H,V,s,du):
    return key(sp+((0,0),(0,0)),U+(H,V),False)
def specs():
    given=defaultdict(lambda:defaultdict(list))
    for g,f,B,c,e in repeat.arithmetic():
        if g==10 or (g==8 and 7-B>1/qs.mass((g,)*4+(f,))):continue
        given[g,f][B].append((c,e))
    for (g,f),byB in sorted(given.items()):
        for sp in repeat.shapes(g,f):
            yield 'repeated',sp,byB
    for c,fs,fac,e,st in one.finite():
        if any(j>2 for j,d,f in fac):continue
        sp=tuple((f,0 if j==1 else d if d%4 else d//4) for j,d,f in fac)
        yield 'single',sp,(c,e)
def validate(inputs):
    count=Counter()
    for tag,sp,rule in inputs:
        ref=old.frames(sp)
        ours=generate(sp)
        rk=set(key(sp,flatten(sp,x)) for x in ref)
        assert set(ours)==rk,(sp,len(ours),len(rk))
        orient={orientkey(sp,*d) for x in ref for d in ref_orients(sp,x)}
        oriented={orientkey(sp,*z):z for U in ours.values() for z in orientations(sp,U)}
        assert orient==set(oriented),(sp,len(orient),len(oriented))
        count[tag,'specs']+=1
        count[tag,'original']+=len(ref)
        count[tag,'orbits']+=len(ours)
        count[tag,'orient orbits']+=len(oriented)
        yield tag,sp,rule,oriented
    print('§16 all static frames, including earlier conjugations',dict(count))
    if count['single','original']==3093:
        assert (count['single','orbits'],count['single','orient orbits'])==(3081,4762)
        assert (count['repeated','original'],count['repeated','orbits'],count['repeated','orient orbits'])==(727,715,524)
    else:assert count['single','original']==1390
if __name__=='__main__':
    for _ in validate(specs()):pass
