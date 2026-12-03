"""Exclude rank 37 by an odd-sector twist moment and a spin determinant.

Place alongside verify_ising_center_rank.py and run with Python 3 + NumPy.
The necessary equalities in Q(zeta_48) are reduced at the split prime of
that program. Every categorical solution would survive all reductions.
"""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import gcd
from functools import reduce
from pathlib import Path
import sys
import numpy as np
if not Path(__file__).with_name("verify_ising_center_rank.py").exists():
    sys.path.append(str(Path(__file__).resolve().parents[1]/"classification"))
from verify_ising_center_rank import (p, zeta, inv, eye, M, low_tables,
                                      all_orbits, factorizations)

roots=np.array([pow(zeta,j,p) for j in range(48)],dtype="int64")

def rank37_tables(k,wanted=37):
    """Reproduce the rank-37 part of the unphased rank enumeration."""
    C,frames=low_tables(k)
    grams=[2*eye+f[:,0].T@f[:,1]+f[:,1].T@f[:,0] for f in frames]
    bound=np.max(grams,axis=0)
    blocks=[np.arange(6),np.arange(6,9)]
    orbits=[all_orbits(k,ix,bound) for ix in blocks]
    cache={}
    for f,gram in zip(frames,grams):
        sols=[]
        for b,ix in enumerate(blocks):
            key=(b,gram[np.ix_(ix,ix)].tobytes())
            if key not in cache:
                fit=[o for o in orbits[b] if np.all(np.array(o).T@np.array(o)<=gram)]
                cache[key]=factorizations(fit,ix,gram)
            sols.append(cache[key])
        low=np.vstack([eye.repeat(2,axis=1),f.reshape(-1,9).T])
        for a,b in product(*sols):
            if len(a)+len(b)!=wanted-18:
                continue
            pure=np.array(a+b).T
            n=np.hstack([low,np.vstack([0*pure,pure])])
            yield C,n

def solve(A,y):
    """Return the unique possible residue vector, or None for inconsistency."""
    H=np.column_stack([A,y])%p
    N=A.shape[1]
    for j in range(N):
        piv=np.flatnonzero(H[j:,j])
        assert len(piv), "odd-sector matrices must be independent"
        v=j+piv[0]
        H[[j,v]]=H[[v,j]]
        H[j]=H[j]*inv(H[j,j])%p
        H=(H-H[:,j,None]*H[j]+(np.arange(len(H))==j)[:,None]*H[j])%p
    return None if H[N:,-1].any() else H[:N,-1]

multiset_cache={}

def twist_options(S,n,odd,low):
    high=[i for i in odd if i>=18]
    groups=defaultdict(lambda:defaultdict(list))
    for i in high:
        size=reduce(gcd,map(int,n[:,i]))
        groups[tuple(n[:,i]//size)][size].append(i)
    assert len(groups)==6
    basis=[]
    for group in groups.values():
        size,idx=next(iter(group.items()))
        col=S[:,idx[0]]*inv(size)%p
        basis.append((col[:,None]*col%p).ravel())
    A=np.array(basis).T
    target=(S[:,:18]*roots[((-low)[:,None]-low)%48]
            -(S[:,:18]*roots[low])@S[:,:18].T)%p
    coeff=solve(A,target.ravel())
    if coeff is None:
        return []
    all_choices=[]
    for group,x in zip(groups.values(),coeff):
        options=[]
        for size,labels in group.items():
            es=combinations_with_replacement(range(0,48,2),len(labels))
            if len(group)==1 and len(labels)>2:
                if len(labels) not in multiset_cache:
                    arr=np.array(list(es),dtype="int16")
                    multiset_cache[len(labels)]=(arr,roots[arr].sum(axis=1)%p)
                arr,mom=multiset_cache[len(labels)]
                es=arr[(mom*size**2-x)%p==0]
            options.append([(int(roots[list(t)].sum())*size**2, list(zip(labels,t)))for t in es])
        good=[]
        for cand in product(*options):
            if (sum(v for v,_ in cand)-x)%p==0:
                good.append([pair for _,rows in cand for pair in rows])
        all_choices.append(good)
    assignments=[]
    for cand in product(*all_choices):
        t=np.zeros(n.shape[1],dtype=int)
        t[:18]=low
        for rows in cand:
            for j,e in rows:t[j]=e
        assignments.append(t)
    return assignments

def test_frame(C,n,k,counts):
    S=C@n%p
    fermion=next(i for i in range(18) if n[3,i] and not n[9:,i].any())
    even=np.flatnonzero(S[fermion]==S[0])
    odd=np.flatnonzero(S[fermion]!=S[0])
    assert (len(even),len(odd))==(22,15)
    assert np.all((S[fermion,odd]+S[0,odd])%p==0)
    twin=np.vstack([M[3]@n[:9], M[3]@n[9:]])
    pairs=[]
    for i in odd:
        if np.array_equal(twin[:,i],n[:,i]):
            continue
        other=np.flatnonzero(np.all(n==twin[:,i,None],axis=0))
        assert len(other)==1
        j=int(other[0])
        if i<j:
            pairs.append((i,j))
    # The exact low Verlinde test is applied by the caller, hence the
    # listed four forced transpositions exhaust all free odd pairs.
    assert len(pairs)==4
    oddreps=set(odd)-{j for _,j in pairs}
    evengroups=defaultdict(list)
    for j in even:
        if j>=18:evengroups[tuple(n[:,j])].append(j)
    assert sorted(map(len,evengroups.values()))==[2,2,6]
    # Modulo 3 the two twists in each even fermion pair coincide.
    evens=[]
    for pot in product(*[combinations_with_replacement(range(3),len(g)//2)
                         for g in evengroups.values()]):
        t=np.zeros(37,dtype=int)
        for g,residues in zip(evengroups.values(),pot):
            t[g]=np.repeat(residues,2)
        evens.append(t)
    evens=np.array(evens)
    conj=C@np.vstack([n[:9],(M[4] if k else eye)@n[9:]])%p
    for ell in range(1,16,2):
        tau=np.array([0,24,3*ell])
        low=((tau[:,None]-tau)%48).ravel().repeat(2)
        oddtw=twist_options(S,n,odd,low)
        counts["twist moments"]+=len(oddtw)
        a,b=np.where((low[:,None]-low)%16!=0)
        W=S[a]*conj[b]%p
        for t in oddtw:
            if any(t[i]!=t[j] for i,j in pairs): continue
            tt=(evens+t)%3
            # [T^3, S T^16 S^-1]=0 requires the displayed low entries to vanish.
            good=np.all((roots[16*tt]@W.T)%p==0,axis=1)
            for q in tt[good]:
                counts["commuting residues"]+=1
                rem=int(q[even].sum()+q[list(oddreps)].sum())%3
                counts[f"det residue {rem}"]+=1

def main():
    from verify_ising_center_rank import P
    for k in [0,1]:
        ring=[np.kron(np.eye(2,dtype="int64"),a) for a in M]
        t=np.block([[0*eye,eye],[M[4] if k else eye,P]])
        ring=np.array(ring+[a@t for a in ring])
        dual=np.r_[np.arange(9),9+(M[4].argmax(1) if k else np.arange(9))]
        tri=tuple(np.array(list(combinations_with_replacement(range(18),3))).T)
        counts=Counter()
        for C,n in rank37_tables(k):
            S=C@n%p
            i,j,l=tri
            vals=(((S[i]*S[j]%p)*S[l]%p)@np.array([inv(x)for x in S[0]]))%p
            L=n[:,:18]
            upper=np.einsum('abc,ai,bj,cl->ijl',ring,L,L,L[dual],optimize=True)[tri]
            if np.all(vals<=upper):
                counts["branches"]+=1
                test_frame(C,n,k,counts)
        print("kappa",k,dict(counts))
        assert counts=={"branches":8,"twist moments":64,"commuting residues":48,
                        "det residue 1":24,"det residue 2":24}

if __name__=="__main__":
    main()
