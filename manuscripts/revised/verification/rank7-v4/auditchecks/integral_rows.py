"""A second rank-seven aggregate-row search. Fractions by factorization
of the last pair. Cramer projection with the free columns taken from the
opposite end of each prefix. Compare the actual oriented row systems.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from multi_prefix import *
import integral as main
import small_integral as orig
def lists():
    return {s for s in fractions(Q(1),7,3) if s[-1]%2==0 and all(s[-1]%f==0 for f in s)}
@cache
def splits(p):
    # A composition is given by separators. Only equal denominators
    # can belong to the same character orbit.
    allb=set()
    for mask in range(32):
        b=[]
        for j,x in enumerate(p[:-1]):
            if not j or (mask>>(j-1))&1:b.append((x,1))
            elif x==b[-1][0]:b[-1]=(x,b[-1][1]+1)
            else:break
        else:allb.add(tuple(sorted(sorted(b),key=lambda z:prod(z))))
    return allb
def determinant(A):
    if len(A)<2:return A[0][0] if A else 1
    r=1
    M=[list(u) for u in A]
    for i in range(len(M)-1):
        j=next((a for a in range(i,len(M)) if M[a][i]),None)
        if j is None:return 0
        if j!=i:
            M[i],M[j]=M[j],M[i]
            r=-r
        a=M[i][i]
        b=M[i-1][i-1] if i else 1
        for k in range(i+1,len(M)):
            for l in range(i+1,len(M)):
                M[k][l]=(a*M[k][l]-M[k][i]*M[i][l])//b
    return r*M[-1][-1]
@cache
def affine(A):
    cols=list(zip(*A)) if A else [()]*7
    for P in combinations(range(6,0,-1),len(A)):
        C=tuple(cols[i] for i in P)
        den=determinant(C)
        if den:break
    else:raise AssertionError(A)
    F=tuple(i for i in I if i not in P)
    coeff=[tuple(-determinant(C[:k]+(cols[j],)+C[k+1:]) for k in range(len(A))) for j in F]
    def extend(j,v):
        w=[0]*7
        w[j]=den
        for x,k in zip(v,P):w[k]=x
        return tuple(w)
    return cols,F,den,tuple(extend(j,v) for j,v in zip(F,coeff))
@cache
def grow(A,f,m):
    cols,F,d,M=affine(A)
    g=m*f
    goal=g*d*d
    result=set()
    def solution(v):
        if any(x%d for x in v):return
        z=tuple(x//d for x in v)
        if any(a<0 and not any(col) for a,col in zip(z[1:],cols[1:])):return
        if any(cols[j]==cols[k] and z[j]>z[k] for j,k in combinations(range(1,7),2)):return
        assert z[0]==m and dot(z,z)==g and all(not dot(x,z) for x in A)
        result.add(z)
    def rec(v,j,b):
        if j==len(F)-1:
            u=M[j]
            l=dot(u,u)
            t=dot(u,v)
            w=t*t+l*(goal-dot(v,v))
            if not sw.issquare(w):return
            for z in {isqrt(w),-isqrt(w)}:
                x,r=divmod(z-t,l)
                if not r:solution(tuple(y+x*h for y,h in zip(v,u)))
            return
        c=cols[F[j]]
        ub=isqrt(b)
        lb=max([0 if not any(c) else -ub]+[v[i]//d for i in F[1:j] if cols[i]==c])
        for x in range(lb,ub+1):
            rec(tuple(y+x*h for y,h in zip(v,M[j])),j+1,b-x*x)
    if f>=m:rec(tuple(m*i for i in M[0]),1,m*(f-m))
    return tuple(sorted(result))
def oriented(p,b):
    def inner(A,k):
        if k==len(b):
            a=[p[-1]*(j==0)-sum(x[j]*(p[-1]//f) for x,(f,m) in zip(A,b)) for j in I]
            if not all(a):return
            assert a[0]==1 and dot(a,a)==p[-1]
            W=tuple(tuple(x if y>0 else -x for x,y in zip(w,a)) for w in A)
            yield tuple(map(abs,a)),W
            return
        for row in grow(A,*b[k]):yield from inner(A+(row,),k+1)
    yield from inner((),0)
def lower():
    d=defaultdict(set)
    for k,u in ((1,[(1,)]),(2,[(1,1)]),(3,[(1,1,1),(1,1,2)]),(4,[(1,)*4,(1,1,2,2),(1,1,1,3)])):
        d[k].update(u)
    for r in [5,6]:
        data=json.loads((sw.BASE/'inputs'/('rank%d.json'%r)).read_text())
        for row in data:
            V=row['simple_dimension_polynomials']
            if all(len(p)==r-4 for p in V):
                v=tuple(abs(x[-1]) for x in V)
                assert all(sum(a*b for a,b in zip(u,v))==v[i]*v[j] for i,F in enumerate(row['N']) for j,u in enumerate(F))
                d[r].add(tuple(sorted(v)))
    assert {l:{dot(u,u) for u in t} for l,t in d.items()}==main.WINDOW
    return d
LOWER=lower()
def allowed(v,D):
    return D%dot(v,v)==0 and dot(v,v) in {dot(d,d) for d in LOWER[len(v)]} and (len(v)<5 or tuple(sorted(v)) in LOWER[len(v)])
def pre(P):
    num=Counter()
    for p in sorted(P):
        D=p[-1]
        B=splits(p)
        assert B=={tuple(z) for z in orig.splits(p)}
        num['profiles']+=1
        for b in sorted(B):
            num['splits']+=1
            result=set(oriented(p,b))
            assert result==set(orig.embeddings(D,b,6)),(p,b)
            num['frames']+=len(result)
            for d,w in sorted(result):
                if any(D%x for x in d):continue
                num['BPS']+=1
                C=list(zip(d,*w))
                if any(sum(x)<0 for x in C):continue
                num['positive']+=1
                if any(not allowed([x for x,y in zip(d,u) if y==u[0]*x],D) for u in w):continue
                num['kernels']+=1
                odd=[u for u,(f,r) in zip(w,b) if f%2]
                if odd and not any(all(dot(u[1:],z)==0 for u in odd) for z in product(
                                *((1,-1) if C.count(x)==1 else (0,1,-1) for x in C[1:]))):continue
                num['sign']+=1
                yield p,b,d,w
    print('Aggregate row search',num)
    assert num==Counter(profiles=7924,splits=18078,frames=25121,BPS=6934,positive=3370,kernels=1733,sign=1581)
def start():
    P=lists()
    assert P=={p for p in orig.profiles() if p[-1]%2==0 and not any(p[-1]%f for f in p)}
    print('Codegrees',len(P),'dimensions',len(set(p[-1] for p in P)),'largest',max(p[-1] for p in P))
    return list(pre(P))
if __name__=='__main__':start()
