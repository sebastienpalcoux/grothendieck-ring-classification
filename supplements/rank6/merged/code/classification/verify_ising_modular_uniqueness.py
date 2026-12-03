"""Exact low-row identification and 34-dimensional determination of S."""
from verify_ising_modular_data import *
from verify_ising_rank40_twists import main as twist_candidates
from verify_ising_center_rank import p,zeta,inv

def isomorphism(R,T,S,E):
    """Match the known low rows and all twists at a split prime."""
    ok=np.array([(S[0,:18]==R[0,i])&(E[:18]==T[i]) for i in range(18)])
    def extend(a):
        if len(a)==18:
            choices={}
            for j in range(18,40):
                choices.setdefault((E[j],tuple(S[a,j])),[]).append(j)
            b=[]
            for i in range(18,40):
                key=T[i],tuple(R[:,i])
                if not choices.get(key):return
                b.append(choices[key].pop(0))
            yield a+b
            return
        i=len(a)
        for j in np.flatnonzero(ok[i]):
            if j not in a and np.array_equal(R[i,:i],S[j,a]) and R[i,i]==S[j,j]:
                yield from extend(a+[j])
    return next(extend([]),None)

def exact_low(n,Eperm):
    """Clear denominators in the relative character formula before comparison."""
    chars0=np.array([[one,one,s2],[one,one,-s2],[one,-one,0*one]])
    ch=np.array([[mul(chars0[i,j],chars0[k,l]) for j,l in product(range(3),repeat=2)]
                 for i,k in product(range(3),repeat=2)])
    for a in range(9):
        if a in (0,1,3,4):
            value=(3*M[8]+2*M[6]+2*M[7])[0]@ch[a]
            rad=mul(4*one+(2 if a in (0,3) else -2)*s2,s3)
            ws=[value+rad,value-rad]
        else:
            w=one if a==8 else roots[12]
            ws=[2*w,-2*w]
        for b,q in enumerate(ws):
            qb=sum(v*roots[-j]for j,v in enumerate(q))
            denom=4*one+mul(q,qb)
            right=48*(n[:9].T@ch[a])+24*np.array([mul(q,v) for v in n[9:].T@ch[a]])
            assert np.array_equal(np.array([mul(denom,v)for v in Eperm[2*a+b]]),
                                  np.array([mul(dA[a],v)for v in right]))

def modrank(mat):
    H=mat.copy()%p
    j=0
    for b in range(H.shape[1]):
        nz=np.flatnonzero(H[j:,b])
        if not len(nz):continue
        h=j+nz[0];H[[j,h]]=H[[h,j]];H[j]=H[j]*inv(H[j,b])%p
        H[j+1:]=(H[j+1:]-H[j+1:,b,None]*H[j])%p;j+=1
    return j

def closure():
    e=np.eye(40,dtype="int64")
    def d(i,j):return e[i]-e[j]
    locks=np.array([d(23,22),d(24,22),d(25,22),d(27,26),d(38,36),d(39,37)])
    x=e[30]+e[31]-e[32]-e[33]
    extra=[x+2*e[34]+2*e[35],x+2*e[36]+2*e[37]]
    K=np.vstack([locks,extra])
    rows=[48*e[:18,:,None]*one,conj[ids[:18]]]
    rows.extend(xi[a*exps%48,ids[:18]] for a in range(48)if np.gcd(a,48)==1)
    A=np.vstack(rows)
    assert not np.einsum('rjf,sj->rsf',A,K).any()
    evals=np.array([pow(zeta,i,p)for i in range(16)])
    assert modrank(A@evals)==32
    assert not K[:,[18,20]].any()
    A=np.vstack([A,xi[exps,ids[[18,20]]]])
    assert not np.einsum('rjf,sj->rsf',A,locks).any()
    assert modrank(A@evals)==34
    # Every difference row times E has zero sum on each equal-label group
    # and vanishes elsewhere, so the candidate preserves their span.
    group=[[22,23,24,25],[26,27],[36,38],[37,39]]
    erows=np.einsum('ri,ijc->rjc',locks,E)
    other=sorted(set(range(40))-set(sum(group,[])))
    assert not erows[:,other].any()
    for cluster in group:assert not erows[:,cluster].sum(axis=1).any()
    # Determine C
    # on the pair sums in the odd quartet, and check its mixed spin block.
    def eq(x,y):assert np.array_equal(x,y)
    h=e[22]+e[23]-e[24]-e[25]
    eplus=d(36,38)+d(37,39);eminus=d(36,38)-d(37,39)
    ii=roots[12]
    eq(h@C@h, -4)
    eq(eplus@C@eplus,-4);eq(eminus@C@eminus,-4)
    eq(eplus@E.transpose(1,0,2).reshape(40,-1),(-48*eplus[:,None]*ii).ravel())
    assert not (C@e[22]+C@e[23]-e[24]-e[25]).any()

def main():
    allres=twist_candidates()
    sem=np.array([pow(zeta,i,p)for i in range(16)],dtype="int64")
    for ell,_,n,t,R in allres:
        for eps in (1,-1):
            EE=E if eps==1 else conj[ids]
            RR=EE@sem%p*inv(48)%p
            perm=isomorphism(R,t,RR,eps*exps%48)
            if perm is not None:
                exact_low(n,EE[np.ix_(perm[:18],perm)])
                break
        else:raise AssertionError("unmatched branching frame")
    closure()
    print("All four low tables match in characteristic zero; forced linear span has dimension 34.")

if __name__=="__main__":main()
