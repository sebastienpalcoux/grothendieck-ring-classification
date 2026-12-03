"""Necessary relative branching and Verlinde tests for the remaining mixed Ising ring.

All calculations are exact. The first section reduces necessary equalities in
Z[zeta_48] at a split prime. A nonnegative integer Verlinde coefficient is
bounded above by the corresponding Hom dimension after restriction.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import isqrt
import numpy as np

p = 786433
assert all(p%i for i in range(2,isqrt(p)+1))
zeta = next(t for t in (pow(i,(p-1)//48,p) for i in range(2,p))
            if pow(t,48,p)==1 and pow(t,24,p)!=1 and pow(t,16,p)!=1)
sqrt2 = (pow(zeta,6,p)+pow(zeta,-6,p))%p
sqrt3 = (pow(zeta,4,p)+pow(zeta,-4,p))%p
imag = pow(zeta,12,p)
assert sqrt2**2%p==2 and sqrt3**2%p==3 and imag**2%p==p-1
inv = lambda z: pow(int(z)%p,-1,p)
eye = np.eye(9,dtype='int64')
ising = np.array([np.eye(3,dtype='int64'),[[0,1,0],[1,0,0],[0,0,1]],[[0,0,1],[0,0,1],[1,1,0]]])
M = np.array([np.kron(a,b) for a,b in product(ising,repeat=2)])
P = 3*M[8]+2*M[6]+2*M[7]
dims = np.array([[1,0],[1,0],[0,1],[1,0],[1,0],[0,1],[0,1],[0,1],[2,0]])
qbase = np.array([[1,1,sqrt2],[1,1,-sqrt2],[1,-1,0]])
chars = np.array([np.kron(a,b)%p for a,b in product(qbase,repeat=2)])
d = dims@np.array([1,sqrt2])%p
u = (3+2*sqrt2+2*sqrt3+sqrt2*sqrt3)%p
D = 4*(1+u*u)%p

def low_tables(k):
    char,weights,rows,opts=[],[],[],[]
    for a in range(9):
        value = int(chars[a]@P[0])%p
        if a in (0,1,3,4):
            radical = (4+(2 if a in (0,3) else -2)*sqrt2)*sqrt3%p
            ws = [(value+s*radical)*inv(2)%p for s in (1,-1)]
            qs = [int(d[a])*inv(4*(1+w*w))%p for w in ws]
        else:
            w = imag if k and a!=8 else 1
            ws = [w,-w];qs = [int(d[a])*inv(8)%p]*2
        char.append(ws);weights.append(qs)
        for w,q in zip(ws,qs):
            rows.append(q*(np.r_[chars[a],w*chars[a]%p])%p)
        options=[]
        for t in product(*(range(i+1) for i in P[a])):
            v=np.array([t,P[a]-t])
            if ((d[a]+u*(v@d%p)-D*np.array(qs))%p).any():continue
            block=np.array(qs)[:,None]*(chars[a,a]+np.array(ws)[:,None]*(v@chars[a]%p))%p
            if np.array_equal(block,block.T): options.append(v)
        opts.append(options)
    compat={}
    for a,b in combinations(range(9),2):
        by_value={}
        for j,v in enumerate(opts[b]):
            block=(np.array(weights[a])[:,None]*(chars[a,b]+np.array(char[a])[:,None]*(v@chars[a]%p)))%p
            by_value.setdefault(tuple(block.ravel()),set()).add(j)
        comp=set()
        for i,v in enumerate(opts[a]):
            block=(np.array(weights[b])[:,None]*(chars[b,a]+np.array(char[b])[:,None]*(v@chars[b]%p)))%p
            for j in by_value.get(tuple(block.T.ravel()),()):comp.add((i,j))
        compat[a,b]=comp
    order=sorted(range(9),key=lambda a:len(opts[a]))
    def backtrack(assigned):
        if len(assigned)==9:
            yield np.array([opts[a][assigned[a]] for a in range(9)])
            return
        a=order[len(assigned)]
        for i in range(len(opts[a])):
            if all((j,i) in compat[b,a] if b<a else (i,j) in compat[a,b]
                   for b,j in assigned.items()):
                yield from backtrack(dict(assigned)|{a:i})
    return np.array(rows),list(backtrack({}))

K=(eye+M[1])@(eye+M[3])
H=K-2*eye
tau=np.diag([1,1,-1,1,1,-1,-1,-1,1])
G=(2*eye-2*(2*eye+M[1]+M[3])+(3*eye+M[2])@K)@tau
def positive_galois_orbit(v,k):
    orbit={tuple(v)}
    for op in ([2*M[4]] if k else [])+[H,G]:
        for t in tuple(orbit):
            w=op@t
            if (w%2).any() or w.min()<0<w.max():return ()
            orbit.add(tuple(abs(w)//2))
    return tuple(sorted(orbit))

def all_orbits(k,ix,bound):
    ans=set()
    for cs in product(*(range(isqrt(int(bound[i,i]))+1)for i in ix)):
        if not any(cs):continue
        v=np.zeros(9,dtype='int64');v[ix]=cs
        a,b=v@dims
        if (v[2]+v[5])%2 or (v[6]+v[7])%2:continue
        # D/d_Z is integral, hence (16+8 sqrt(2))/(a+b sqrt(2)) is integral.
        n=int(a*a-2*b*b)
        if (16*a-16*b)%n or (8*a-16*b)%n:continue
        o=positive_galois_orbit(v,k)
        if not o or tuple(v)!=min(o):continue
        o=set(o)|{tuple(M[3]@t) for t in o}
        t=tuple(sorted(t for t in o for _ in range(2 if ix[0]==6 else 1)))
        if np.all(np.array(t).T@np.array(t)<=bound):ans.add(t)
    return sorted(ans)

def factorizations(orbits,ix,gram):
    i,j=np.triu_indices(len(ix))
    target=tuple(map(int,gram[ix[i],ix[j]]));cols=[]
    for o in orbits:
        v=np.array(o)[:,ix]
        cols.append(tuple(map(int,(v.T@v)[i,j])))
    @lru_cache(None)
    def visit(rhs):
        if max(rhs)==0:return [()]
        fit=[j for j,v in enumerate(cols) if all(a<=b for a,b in zip(v,rhs))]
        _,row=min((sum(cols[j][h]>0 for j in fit),h) for h,c in enumerate(rhs) if c)
        answers=set()
        for j in fit:
            if not cols[j][row]:continue
            remainder=tuple(b-a for a,b in zip(cols[j],rhs))
            for x in visit(remainder):answers.add(tuple(sorted((j,)+x)))
        return list(answers)
    return [[v for j in c for v in orbits[j]] for c in visit(target)]

def check(k):
    C,frames=low_tables(k)
    grams=[2*eye+f[:,0].T@f[:,1]+f[:,1].T@f[:,0] for f in frames]
    bound=np.max(grams,axis=0)
    orbits=[all_orbits(k,ix,bound) for ix in [np.arange(6),np.arange(6,9)]]
    rings=[np.kron(np.eye(2,dtype='int64'),m) for m in M]
    t=np.block([[0*eye,eye],[M[4] if k else eye,P]])
    rings=np.array(rings+[m@t for m in rings])
    tri=np.array(list(combinations_with_replacement(range(18),3))).T
    invs=np.r_[np.arange(9),9+(M[4].argmax(1) if k else np.arange(9))]
    cache={};ngram=0;survivors=Counter()
    for f,gram in zip(frames,grams):
        sols=[]
        for idx,ix in enumerate([np.arange(6),np.arange(6,9)]):
            key=(idx,gram[np.ix_(ix,ix)].tobytes())
            if key not in cache:
                valid=[o for o in orbits[idx] if np.all(np.array(o).T@np.array(o)<=gram)]
                cache[key]=factorizations(valid,ix,gram)
            sols.append(cache[key])
        low=np.vstack([eye.repeat(2,axis=1),f.reshape(-1,9).T])
        for v,w in product(*sols):
            ngram+=1
            pure=np.array(v+w).T
            n=np.hstack([low,np.vstack([0*pure,pure])])
            S=C@n%p
            reciprocals=np.array([inv(q)for q in S[0]])
            i,j,l=tri
            vals=(((S[i]*S[j]%p)*S[l]%p)@reciprocals)%p
            upper=np.einsum('abc,ai,bj,cl->ijl',rings,low,low,low[invs],optimize=True)[tuple(tri)]
            if np.all(vals<=upper):
                unit=next(i for i in range(18) if low[0,i] and low[9:,i].sum()==0)
                fermion=next(i for i in range(18) if low[3,i] and low[9:,i].sum()==0)
                assert unit==0
                central=np.count_nonzero((S[fermion]-S[unit])%p==0)
                assert central==22
                survivors[n.shape[1]]+=1
    assert (len(frames),ngram,survivors)==(192 if k else 576,96,{37:8,40:8})
    print('kappa',('1','(g,g)')[k],len(frames),'frames;',ngram,'Gram tables;',dict(survivors))

if __name__=='__main__':
    check(0)
    check(1)
