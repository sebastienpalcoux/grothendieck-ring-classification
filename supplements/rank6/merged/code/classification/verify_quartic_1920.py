"""Exact twist columns and integer separation for all six trace-1920 tensors."""
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path
import json
import numpy as np
import sympy as sp
import verify_quartic_1920_frames as q

ZERO=(0,0,0,0)
ONE=(1,0,0,0)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(a,k):
    return tuple(k*x for x in a)


def integral(v,h):
    # In the integer basis 1, sqrt2, sqrt3, (sqrt2+sqrt6)/2.
    a,b,c,d=v
    return a%h==0 and c%h==0 and (2*d)%h==0 and (b-d)%h==0


def trace_choices(flags,third):
    c=[(4,0,0,0),(0,1,0,1)]
    for j in range(2,25):
        n=q.multiply(c[-1],c[1])
        assert all(v%2==0 for v in n)
        c.append(tuple(v//2-w for v,w in zip(n,c[-2])))
    assert c[24]==c[0]
    if 'unit' in flags:
        orders_limit=1
    elif 'pointed' in flags:
        orders_limit=2
    elif 'eight' in flags:
        orders_limit=8
    elif 'two' in flags:
        orders_limit=16
    else:
        orders_limit=144
    moments=range(1,4 if third else 3)
    options={tuple(c[(k*n//6)%24] if k*n%6==0 else ZERO for n in moments)
             for k in range(144) if orders_limit*k%144==0}
    if not flags.intersection({'unit','pointed','eight'}):
        options.add(tuple(ZERO for _ in moments))
    return options


def columns(i,fr,tensor,k,l,stage):
    matrices=np.array(tensor,dtype=np.int64).reshape(6,6,6)
    gram=sp.Matrix(sum(v@v.T for v in matrices).tolist())
    caps=list(map(isqrt,gram.diagonal()))
    determinant=int(gram.det())
    adjugate=np.array(gram.adjugate(),dtype=np.int64)
    assert max(abs(int(a)) for a in adjugate.flat)*sum(caps)**2<2**63
    p=q.VACUUM
    other=[q.conjugate(p,s) for s in q.GALOIS]
    allowed={scale(h,2) for h in [p]+other}|{(24,0,0,0)}
    pairs=list(combinations_with_replacement(range(6),2))
    grid=np.zeros((np.prod([z+1 for z in caps[2:]]),6),dtype=np.int64)
    grid[:,2:]=np.array(list(product(*(range(z+1) for z in caps[2:]))))
    counts=[0,0]
    rays=json.loads(Path(__file__).with_name('quartic_1920_rays.json').read_text())[f'{stage}-{i}']
    for e,g0 in product(range(2),range(caps[1]+1)):
        grid[:,0],grid[:,1]=e,g0
        for xx in grid[np.sum((grid@adjugate)*grid,axis=1)<=determinant]:
            x=tuple(map(int,xx))
            if not any(x):
                continue
            z=q.multiply(p,tuple(dot(x,c) for c in zip(*fr)))
            cons=[q.conjugate(z,s) for s in q.GALOIS]
            adj=q.multiply(q.multiply(cons[0],cons[1]),cons[2])
            n,*rest=q.multiply(z,adj)
            assert not any(rest)
            if not integral(scale(adj,96),n) or any(not integral(q.multiply(adj,h),n) for h in cons):
                continue
            if e and z not in allowed:
                continue
            if e and z!=(24,0,0,0):
                target=[int(j==0)+Fraction(q.constant_term(y,add(z,scale(p,-2))),48) for j,y in enumerate(fr)]
                if list(x)!=target:
                    continue
            h,w=x[0]-x[1],x[k]-x[l]
            if not all(integral(scale(adj,48*t),n) for t in (h,w)):
                continue
            flags={name for name,test in (('two',h or w),('eight',z[1]),('unit',e),('pointed',g0)) if test}
            counts[0]+=1
            for t1,t2,*extra in trace_choices(flags,stage!='basic'):
                col=[384*x[j]*x[m] for j,m in pairs]
                for t in (t1,t2):
                    v=q.multiply(z,t)
                    for xx in x:
                        col.extend(xx*s for s in v)
                # STS on the sum of both codegree-four induction rows.
                v=add(scale(t1,2*h),scale(ONE,-16*int(bool(e and z==(24,0,0,0)))))
                for xx in x:
                    col.extend(96*xx*s for s in v)
                if stage!='basic':
                    # STS at each of the three other vacuum rows.
                    for v in cons:
                        yz=q.multiply(v,t1)
                        for xx in x:
                            col.extend(xx*s for s in yz)
                    tri=q.multiply(z,extra[0])
                    for j,xx in enumerate(x):
                        keep=(0,1,2,3) if j in (0,1) or (i==1 and j==2) or (stage=='free' and j in (2,3)) else (1,2,3)
                        col.extend(xx*tri[s] for s in keep)
                assert all(dot(row,col)>=0 for row in rays)
                counts[1]+=1

    assert counts=={'basic':[253,1186],'third':([391,1911] if i==1 else [304,1578]),'free':[304,1578]}[stage]
    signs=set()
    for sig in product((-1,1),repeat=4):
        val=[1,1,*sig]
        signs.add(tuple(val))
        val[k]=val[l]=0
        signs.add(tuple(val))
    leftover=(1,1,0,0,-1,1)
    if i==2 and stage=='third':
        signs.remove(leftover)
    if stage=='free':
        signs={leftover}
    vacuum_targets=[]
    for pc in other:
        for j,y in enumerate(fr):
            val=int(j==0)+Fraction(q.constant_term(y,add(pc,scale(p,-1))),24)
            assert val.denominator==1
            vacuum_targets.extend((384*int(val),0,0,0))
    for sig in signs:
        target=[384*int(gram[j,m]) for j,m in pairs]
        for vec in ((1,0,0,0,0,0),sig):
            for xx in vec:
                target.extend((384*xx,0,0,0))
        target.extend([0]*24)
        if stage!='basic':
            target.extend(vacuum_targets)
        for h2,h3 in (product((-192,384),repeat=2) if stage=='free' else [(0,0)]):
            b=target.copy()
            if stage!='basic':
                for j in range(6):
                    keep=(0,1,2,3) if j in (0,1) or (i==1 and j==2) or (stage=='free' and j in (2,3)) else (1,2,3)
                    value=(384,0,h2,h3,0,0)[j]
                    b.extend(value*int(h==0) for h in keep)
            assert min(dot(row,b) for row in rays)<0
    print(i,stage,counts,len(rays),"integer separating functionals")


def check():
    assert q.multiply(q.GLOBAL_DIMENSION,q.VACUUM)==(48,0,0,0)
    candidates=q.candidate_dimensions()
    frames=q.dimension_bases(candidates)
    assert len(candidates)==16 and len(frames)==3
    for i,fr in enumerate(frames):
        tables=q.reconstruct([fr])
        mu=(34,12,16)[i]
        assert sorted((d,max(v)) for d,v in tables)==[(-4,mu),(1,mu)]
        k,l=next((k,l) for k in range(2,6) for l in range(k+1,6) if fr[k]==fr[l])
        for d,tensor in tables:
            assert any(tensor[36+6*j+j]==1 for j in range(2,6))
            if i==1:
                assert tensor[86]==0 and tensor[84]==1
            if i==2 and d<0:
                assert tensor[42*k+l]==tensor[42*l+k]==1
        columns(i,fr,tables[0][1],k,l,'basic' if i==0 else 'third')
        if i==2:
            columns(i,fr,tables[0][1],k,l,'free')


if __name__=='__main__':
    check()
