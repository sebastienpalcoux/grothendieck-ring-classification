"""Exact zero/one spectrum tests, Liu--Palcoux--Ren--Vercleyen Thms6.8/6.9.

Ordered fusion coefficients are N[a,b,c]; no commutativity assumption.
This is a search for a decisive witness, not a categorification certificate.
"""
import numpy as np
from collections import defaultdict
from itertools import product
from pathlib import Path
import json
import argparse


def ty_extension(n=5,k=8):
    r=2*n+2;x=n;s=n+1;off=n+2
    N=np.zeros((r,r,r),dtype=np.int64)
    for i,j in product(range(n),repeat=2):
        N[i,j,(i+j)%n]=1
        N[i,off+j,off+(i+j)%n]=1
        N[off+j,i,off+(j-i)%n]=1
        N[off+i,off+j,(i-j)%n]=1
        N[off+i,off+j,x]=k
    for i in range(n):
        N[i,x,x]=N[x,i,x]=1
        N[i,s,s]=N[s,i,s]=1
        N[s,off+i,x]=N[off+i,s,x]=1
        N[x,off+i,s]=N[off+i,x,s]=1
        N[x,off+i,off:]=N[off+i,x,off:]=k
    N[x,x,:n]=1;N[x,x,x]=n*k
    N[s,s,:n]=1;N[x,s,off:]=N[s,x,off:]=1
    dual=np.array([(-i)%n for i in range(n)]+list(range(n,r)))
    assert np.array_equal(np.einsum('abm,mcd->abcd',N,N),np.einsum('bcm,amd->abcd',N,N))
    assert np.array_equal(N[:,:,0],np.eye(r,dtype=int)[dual])
    return N,dual


def search(N,dual,stop=True):
    r=len(N);supp={(a,b):np.flatnonzero(N[a,b]).tolist() for a,b in product(range(r),repeat=2)}
    assert r<63
    mask=np.array([[sum(1<<c for c in supp[a,b]) for b in range(r)] for a in range(r)],dtype=np.int64)
    dots=np.einsum('abk,cdk->abcd',N,N)
    left=defaultdict(list);right=defaultdict(list)
    # These are the two three-vertex halves of an admissible prism.
    for i4,i5,i1 in product(range(r),repeat=3):
        for i2 in supp[i5,i4]:
            for i6 in supp[i4,i1]:
                for i3 in supp[i5,i6]:
                    if N[i2,i1,i3]>1:continue
                    left[i1,i2,i3].append((i4,i5,i6))
    for i2,i7,i9 in product(range(r),repeat=3):
        for i1 in supp[i7,i9]:
            for i8 in supp[i2,i7]:
                for i3 in supp[i8,i9]:
                    if N[i2,i1,i3]>1:continue
                    right[i1,i2,i3].append((i7,i8,i9))
    counts={'zero':0,'one':0,'prisms_considered':0}
    first={}
    for (i1,i2,i3),aa in left.items():
        mult=int(N[i2,i1,i3])
        if mult not in (0,1):continue
        bb=right.get((i1,i2,i3),[])
        if mult==1:
            aa=[a for a in aa if 1 in (dots[a[1],a[2],i2,i1],dots[a[1],a[0],i3,dual[i1]],dots[i2,dual[a[0]],i3,dual[a[2]]])]
            bb=[b for b in bb if 1 in (dots[i2,i1,b[1],b[2]],dots[i2,b[0],i3,dual[b[2]]],dots[b[1],dual[b[0]],i3,dual[i1]])]
        if not bb:continue
        bb=np.array(bb,dtype=np.int64)
        for i4,i5,i6 in aa:
            counts['prisms_considered']+=len(bb)
            i7,i8,i9=bb.T
            specs=mask[i4,i7]&mask[dual[i5],i8]&mask[i6,dual[i9]]
            if mult==1:
                hits=np.flatnonzero(specs==0)
            else:
                hits=np.flatnonzero((specs!=0)&((specs&(specs-1))==0))
                if len(hits):
                    a7,a8,a9=bb[hits].T
                    a0=np.array([int(specs[h]).bit_length()-1 for h in hits])
                    keep=(N[i4,a7,a0]*N[dual[i5],a8,a0]*N[i6,dual[a9],a0]==1)
                    keep&=(dots[i5,a0,i2,a7]==1)|(dots[i5,i4,a8,dual[a7]]==1)|(dots[i2,dual[i4],a8,dual[a0]]==1)
                    keep&=(dots[i5,i6,a8,a9]==1)|(dots[i5,a0,i3,dual[a9]]==1)|(dots[a8,dual[a0],i3,dual[i6]]==1)
                    keep&=(dots[i4,i1,a0,a9]==1)|(dots[i4,a7,i6,dual[a9]]==1)|(dots[a0,dual[a7],i6,dual[i1]]==1)
                    hits=hits[keep]
            for hit in hits:
                i7,i8,i9=map(int,bb[hit]);spec=int(specs[hit])
                if mult==1:
                    kind='zero';tup=[i1,i2,i3,i4,i5,i6,i7,i8,i9]
                else:
                    i0=int(spec).bit_length()-1
                    kind='one';tup=[i0,i1,i2,i3,i4,i5,i6,i7,i8,i9]
                counts[kind]+=1;first.setdefault(kind,tup)
                if stop:return dict(counts,first=first)
    return dict(counts,first=first)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--rank18',action='store_true')
    parser.add_argument('--certificate',type=Path,default=Path(__file__).with_suffix('.json'))
    args=parser.parse_args()
    # Exact regression: the rank-four example in Proposition6.11 has both obstructions.
    test=np.array([np.eye(4,dtype=int),[[0,1,0,0],[1,1,0,1],[0,0,1,1],[0,1,1,2]],
        [[0,0,1,0],[0,0,1,1],[1,1,1,0],[0,1,0,2]],
        [[0,0,0,1],[0,1,1,2],[0,1,0,2],[1,2,2,3]]])
    regression=search(test,np.arange(4),False)
    assert regression['zero']>0 and regression['one']>0,regression
    print('Known obstruction regression:',regression,flush=True)
    N,dual=ty_extension()
    result=search(N,dual,False)
    print('Rank12 TY extension:',result,flush=True)
    out={'regression_rank4':regression,'rank12':result}
    assert result['zero']==result['one']==0
    if args.rank18:
        from r11_near_generalized_rotations import N as residual
        result18=search(residual,np.arange(18),False)
        assert result18['zero']==result18['one']==0
        out['rank18']=result18
        print('Rank18 residual datum:',result18,flush=True)
    out['scope']='Zero/one-spectrum obstruction hypotheses only; no pentagon or associator solution.'
    args.certificate.write_text(json.dumps(out,indent=2)+'\n')
