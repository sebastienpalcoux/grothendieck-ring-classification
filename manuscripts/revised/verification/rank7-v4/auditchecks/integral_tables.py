"""Check §5.4 by direct matching of two half-slices.
Join on symmetric triples. Check the full associativity law, character
idempotents and Casimir, then canonicalize using a different partition.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from integral_rows import *
from itertools import combinations_with_replacement as cwr
R=range(1,7)
PAIRS=tuple(cwr(R,2))
U=tuple(product(I,repeat=3))
def allstar(C):
    def rec(B):
        if not B:
            yield {0:0}
            return
        x=B[0]
        for y in B:
            if C[x]!=C[y]:continue
            for t in rec([v for v in B if v!=x and v!=y]):
                yield {**t,x:y,y:x}
    for t in rec(R):yield tuple(t[i] for i in I)
def slices(i,j,e,d,a,u,t):
    # Split at approx equal Cartesian volume, independent of numerical rank.
    b=d[i]*d[j]-e
    cap={k:min(d[k],d[i],d[j],b//d[k],t[k] if e else b) for k in R}
    if e and t[0]<1:return
    L,V=[],[]
    p=q=1
    for k in sorted(R,key=cap.get,reverse=True):
        if p<=q:L.append(k);p*=1+cap[k]
        else:V.append(k);q*=1+cap[k]
    parts=defaultdict(list)
    Y=[r[i]*r[j]-e for r in a]
    def partial(S):
        H=[tuple(r[k] for k in S) for r in a]
        for x in product(*(range(cap[k]+1) for k in S)):
            yield x,tuple(dot(x,r) for r in H)
    for x,z in partial(V):parts[z].append(x)
    for x,z in partial(L):
        want=tuple(r-v for r,v in zip(Y,z))
        for y in parts.get(want,()):
            h=[e]+[0]*6
            for k,v in zip(L+V,x+y):h[k]=v
            if e and any(dot(r,h) and dot(r,h)<r[0] for r in u):continue
            yield tuple(h)
def systems(b,d,w):
    C=list(zip(d,*w))
    t=list(map(sum,C))
    a=[d]+[x for x in w if x[0]==1]
    u=[x for x in w if x[0]>1]
    parts={}
    for i,j in sorted(PAIRS,key=lambda k:d[k[0]]*d[k[1]]):
        opt=[0,1] if C[i]==C[j] else [0]
        parts[i,j]={v:set(slices(i,j,v,d,a,u,t)) for v in opt}
        if not any(parts[i,j].values()):return
    for star in allstar(C):
        result={(i,j):parts[i,j][int(star[i]==j)] for i,j in PAIRS}
        if all(result.values()):yield star,result
def charpoly(N):
    # det(XI-N) by the subset recurrence. Used also to check the
    # recovered formal codegrees independently from the orbit search.
    m=len(N)
    state={0:(1,)}
    for i,row in enumerate(N):
        nxt=defaultdict(lambda:[0]*(i+2))
        for mask,p in state.items():
            for j,x in enumerate(row):
                if mask>>j&1:continue
                s=(-1)**((mask>>(j+1)).bit_count())
                out=nxt[mask|1<<j]
                for k,z in enumerate(p):
                    out[k]-=x*s*z
                    if j==i:out[k+1]+=s*z
        state=nxt
    return tuple(state[(1<<m)-1])
def poly(F):
    a=[1]
    for f in F:a=[-f*x+y for x,y in zip(a+[0],[0]+a)]
    return tuple(a)
def valid(N,d,star,p,b,W):
    # Compare N matrices to products directly in the basis.
    for i,j,l in U:
        if i==0 or j==0 or l==0:continue
        if i>=l:continue
        for k in I:
            if sum(N[i][j][a]*N[a][l][k]-N[j][l][a]*N[i][a][k] for a in I):return False
    C=[[sum(dot(x,y) for x,y in zip(A,B)) for B in N] for A in N]
    for (f,m),w in zip(b,W):
        if any(dot(r,w)!=f*z for r,z in zip(C,w)):return False
        if any(sum(w[i]*w[j]*N[i][j][k] for i,j in product(I,repeat=2))!=f*w[k] for k in I):return False
    assert charpoly(C)==poly(p),(d,p,C)
    assert all(N[i][j][k]==N[j][i][k]==N[star[i]][k][j] for i,j,k in U)
    return True
def joins(star,d,w,b,p,T):
    tr=list(map(sum,zip(d,*w)))
    # Identify variables by permutations of all three entries.
    # Do not quotient by * here. Impose it as a separate equality.
    triples={t:k for k,t in enumerate(cwr(R,3))}
    def key(i,j,k):return triples[tuple(sorted((i,j,k)))]
    du=[key(star[i],star[j],star[k]) for i,j,k in triples]
    pos={(i,j):[key(i,j,k) for k in R] for i,j in T}
    trace=[[key(i,star[i],k) for i in R] for k in R]
    def visit(z,Todo):
        if not Todo:
            if any(sum(z[x] for x in c)!=h for c,h in zip(trace,tr[1:])):return
            def coef(i,j,k):
                if not i:return int(j==k)
                if not j:return int(i==k)
                return int(j==star[i]) if not k else z[key(i,j,star[k])]
            N=tuple(tuple(tuple(coef(i,j,k) for k in I) for j in I) for i in I)
            if valid(N,d,star,p,b,w):yield N
            return
        # Take any constrained slice with the fewest free entries.
        pick=min(Todo,key=lambda v:(sum(z[x]<0 for x in pos[v]),len(T[v])))
        more=Todo-{pick}
        K=pos[pick]
        for sl in T[pick]:
            if any(z[k]>=0 and z[k]!=a for k,a in zip(K,sl[1:])):continue
            sol=z.copy()
            for k,a in zip(K,sl[1:]):
                if sol[du[k]]>=0 and sol[du[k]]!=a:break
                sol[k]=sol[du[k]]=a
            else:
                if any(sum(max(0,sol[x]) for x in c)>h for c,h in zip(trace,tr[1:])):continue
                yield from visit(sol,more)
    yield from visit([-1]*len(triples),set(PAIRS))
def key(N):
    h=defaultdict(list)
    for i in R:
        sig=tuple(sorted(tuple(sorted(y)) for y in N[i]))
        h[sig].append(i)
    return min(tuple(N[i][j][k] for i,j,k in product((0,)+sum(t,()),repeat=3))
               for t in product(*(permutations(h[q]) for q in sorted(h))))
def run(P):
    stats=Counter()
    unique={}
    keys={}
    for p,b,d,w in P:
        ours=dict(systems(b,d,w))
        D=p[-1]
        ref=dict(orig.systems(D,b,d,w))
        assert ours=={a:{ij:set(t) for ij,t in v.items()} for a,v in ref.items()},(p,b,d,w)
        for star,op in ours.items():
            stats['duals']+=1
            T=set(joins(star,d,w,b,p,op))
            assert T==set(orig.solve(d,b,w,star,ref[star]))
            stats['tables']+=len(T)
            for N in T:
                k=key(N)
                target=orig.can(d,N)
                assert keys.setdefault(k,target)==target
                unique.setdefault(k,(D,d,star,p,N))
    assert len(set(keys.values()))==len(keys)
    stats['unique']=len(unique)
    print('Slices and joins',stats)
    assert stats==Counter(duals=668,tables=394,unique=86)
    return list(unique.values())
if __name__=='__main__':run(start())
