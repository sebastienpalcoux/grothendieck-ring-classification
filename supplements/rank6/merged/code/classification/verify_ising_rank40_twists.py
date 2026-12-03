"""Determine the rank-40 relative duality and twist spectrum, up to reversal.

Requires verify_ising_rank37_exclusion.py and its accompanying unphased
branching checker. Each necessary equality is tested at the same split prime.
"""
from verify_ising_rank37_exclusion import *
from verify_ising_center_rank import P,d,G,sqrt2

def admissible_tables(k):
    ring=[np.kron(np.eye(2,dtype="int64"),a) for a in M]
    t=np.block([[0*eye,eye],[M[4] if k else eye,P]])
    ring=np.array(ring+[a@t for a in ring])
    dual=np.r_[np.arange(9),9+(M[4].argmax(1) if k else np.arange(9))]
    tri=tuple(np.array(list(combinations_with_replacement(range(18),3))).T)
    for C,n in rank37_tables(k,40):
        S=C@n%p
        i,j,l=tri
        vals=(((S[i]*S[j]%p)*S[l]%p)@np.array([inv(x)for x in S[0]]))%p
        L=n[:,:18]
        upper=np.einsum('abc,ai,bj,cl->ijl',ring,L,L,L[dual],optimize=True)[tri]
        if np.all(vals<=upper):
            yield C,n

def run(C,n,k,stats,results):
    S=C@n%p
    ferm=next(i for i in range(18) if n[3,i] and not n[9:,i].any())
    even=np.flatnonzero(S[ferm]==S[0]);odd=np.flatnonzero(S[ferm]!=S[0])
    assert (len(even),len(odd))==(22,18)
    twin=np.vstack([M[3]@n[:9],M[3]@n[9:]])
    forced=[];untouched=[]
    for i in odd:
        if np.array_equal(twin[:,i],n[:,i]):
            untouched.append(i)
        else:
            match=np.flatnonzero(np.all(n==twin[:,i,None],axis=0))
            assert len(match)==1
            if i<match[0]:forced.append((i,match[0]))
    assert len(forced)==4
    gr=defaultdict(list)
    for i in even:
        if i>=18:gr[tuple(n[9:,i])].append(i)
    a,b,c=sorted(gr,key=lambda q:(len(gr[q]),q))
    assert [len(gr[q])for q in [a,b,c]]==[2,2,6]
    assert np.array_equal(abs(G@a)//2,b) or np.array_equal(abs(G@b)//2,a)
    # The square-Galois law at 13 identifies the twist multisets of a and b.
    ints=list(range(0,24,2))
    full=[]
    for e in ints:
        for xyz in combinations_with_replacement(ints,3):
            v=np.zeros(40,dtype=int)
            v[gr[a]]=v[gr[b]]=[e,e+24]
            v[gr[c]]=[w for q in xyz for w in (q,q+24)]
            full.append(v)
    full=np.array(full)
    conj=C@np.vstack([n[:9],(M[4] if k else eye)@n[9:]])%p
    for ell in range(1,16,2):
        tau=np.array([0,24,3*ell]);alpha=((tau[:,None]-tau)%48).ravel()
        low=alpha.repeat(2)
        # Reduce each product separately to keep the arithmetic integral.
        coeff=S[0]*(n[9:].T@(d*roots[(-2*alpha)%48]%p)%p)%p
        coeff=coeff*inv(4)%p
        # Multiplicity of (1,s)t in (F(z))b equals the coefficient of
        # (1,s)b in the decoration of F(z); all b are self-dual.
        coeff_s=S[0]*(n[9:].T@(M[2]@(d*roots[(-2*alpha)%48]%p))%p)%p
        coeff_s=coeff_s*inv(4)%p
        ix,iy=np.where((low[:,None]-low)%16!=0)
        W=S[ix]*conj[iy]%p
        # There are at most 90 residues for the even labels. Cache the
        # commutator columns before combining them with odd-twist assignments.
        evenpts,group=np.unique(full%3,axis=0,return_inverse=True)
        sum0=(roots[16*evenpts[:,even]]@W[:,even].T)%p
        for t in twist_options(S,n,odd,low):
            stats["odd"]+=1
            if any(t[i]!=t[j] for i,j in forced):continue
            available=[]
            for (q,e),num in Counter((tuple(n[:,i]),t[i]) for i in untouched).items():
                available.extend([e]*(num//2))
            # Centre rank 40 requires seven free odd pairs in all.
            from itertools import combinations
            costs={sum(y)%12 for y in combinations(available,3)}
            if not costs:continue
            known=roots[16*(t%3)]@W.T%p
            # Low even labels occur in sum0 with temporary twist 0, and
            # are already included in known with their correct exponents.
            high=np.array([i for i in even if i>=18])
            known=(known-W[:,high].sum(axis=1))%p
            loweven=np.array([i for i in even if i<18])
            comm=np.all((sum0-W[:,loweven].sum(axis=1)+known)%p==0,axis=1)
            ts=full[comm[group]]+t
            if not len(ts):continue
            total=(ts.sum(axis=1)-sum(t[j]for _,j in forced))%12
            ts=ts[np.isin(total,list(costs))]
            stats["det and commute"]+=len(ts)
            if not len(ts):continue
            nu=(roots[(2*ts)%48]@coeff)%p
            ts=ts[np.isin(nu,[0] if k else [1,p-1])]
            stats["second indicator"]+=len(ts)
            for row in ts:
                nus=int(roots[(2*row)%48]@coeff_s%p)
                if not k:
                    assert nus==p-2
                if nus in ([0] if k else [1,p-1]):
                    stats["second indicator of (1,s)t"]+=1
                    results.append((ell,tuple(sorted(row)),n,row,S))

def main():
    witness=Path(__file__).with_name("ising_center_40.json")
    import json
    head=json.loads(witness.read_text())
    orig=np.array(head["T"])
    survivors=[]
    for k in [0,1]:
        stats=Counter();results=[]
        for C,n in admissible_tables(k):
            stats["branches"]+=1
            run(C,n,k,stats,results)
        print("kappa",k,dict(stats))
        print("surviving Ising exponents",Counter(q[0]for q in results))
        for ell,s,n,t,S in results:
            assert s in (tuple(sorted(orig)),tuple(sorted((-orig)%48)))
        assert stats["branches"]==8
        assert (stats["odd"],stats["det and commute"],stats["second indicator"])==(448,2560,4)
        assert sorted(q[0] for q in results)==([3,5,11,13] if k else [])
        survivors.extend(results)
    return survivors
if __name__=="__main__":main()
