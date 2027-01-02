"""§5.4 rotation forms including the prescribed rows.
Use a smallest-branch row strategy in the symmetric integer form.
Positive semidefiniteness is certified from characteristic polynomials.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from integral_center import *
from math import lcm
def positive(M):
    # All eigenvalues are real and det(tI+M) has no positive
    # root iff its coefficients are nonnegative for a symmetric M.
    if any(M[i][i]<0 for i in range(len(M))):return False
    assert all(tuple(r)==c for r,c in zip(M,zip(*M)))
    return all(x>=0 for x in charpoly([[-z for z in row] for row in M]))
def rotate(p,N,h,m,f,W,A,U):
    J=range(len(f))
    b,D=p-1,f[0]
    X=[r[i] for i,r in enumerate(N)]
    if p==3:X=[tuple(sum(x[k]*r[k][j] for k in I) for j in I) for x,r in zip(X,N)]
    cuts=[[dot(q,r) for q in X] for r in U]
    fixed=[[None for _ in J] for _ in J]
    steps={}
    z=lcm(*m)
    caps=[z//k for k in m]
    def step(i,j):
        if f[i]%p or f[j]%p:return lcm(m[i]*D//f[i],m[j]*D//f[j])
        return lcm(m[i]*D//f[i],m[j]*D//f[j],p*D//f[i],p*D//f[j])
    for i,j in product(J,repeat=2):
        if f[i]%p or f[j]%p:fixed[i][j]=b*A[i][j]
        steps[i,j]=step(i,j)
    h0={j:b for j in I if j==0}
    def valid(i,V):
        if any(V[j]%steps[i,j] for j in J) or sum(V)!=b*m[i]*D:return False
        if sum(x*x*g for x,g in zip(V,caps))>(b*D)**2*z*m[i]:return False
        v=[x//n for x,n in zip(V,m)]
        for j,C in enumerate(zip(*W)):
            a,r=divmod(dot(v,C),D)
            t=cuts[i][j]
            if r or not -t<=a<=b*t or (a+t)%p:return False
            if h.get(j)==p and a!=b*W[i][j]:return False
            if p==3 and h.get(j)==2 and a!=2*U[i][j]:return False
        return True
    def available(idx):
        return [j for j in J if j!=idx and fixed[idx][j] is None]
    def limit(i,j):
        return isqrt(m[i]*m[j]*(b*D)**2)//steps[i,j]
    def cost(i):
        return prod(1+2*limit(i,k) for k in available(i))
    def rec(left):
        if not left:
            yield tuple(tuple(x) for x in fixed)
            return
        i=min(left,key=lambda r:(cost(r),r))
        todo=sorted(available(i),key=lambda j:limit(i,j))
        known=[j for j in J if fixed[i][j] is not None]
        S=b*D*m[i]-sum(fixed[i][j] for j in known)
        B=(b*D)**2*m[i]*z-sum(caps[j]*fixed[i][j]**2 for j in known)
        def visit(a,s,T):
            if T<0:return
            if a==len(todo):
                if s%steps[i,i] or s*s*caps[i]>T:return
                fixed[i][i]=s
                if valid(i,fixed[i]):yield from rec(left-{i})
                fixed[i][i]=None
                return
            j=todo[a]
            g=steps[i,j]
            n=isqrt(T//caps[j])//g
            for v in range(-n*g,n*g+1,g):
                fixed[j][i]=fixed[i][j]=v
                yield from visit(a+1,s-v,T-caps[j]*v*v)
            fixed[j][i]=fixed[i][j]=None
        yield from visit(0,S,B)
    if all(valid(i,fixed[i]) for i in J if f[i]%p):
        yield from rec({i for i in J if f[i]%p==0})
def tests(A,V,Z,D,m):
    J=range(len(m))
    def P(x,y,z,a):
        return positive([[x*D*m[i]*(i==j)+y*A[i][j]+z*V[i][j]+a*Z[i][j] for j in J] for i in J])
    return [P(2,2*b*t,2*t,b) for t in (-1,1) for b in (-1,2)]
def final(data):
    rank=Counter()
    triples=Counter()
    by=defaultdict(set)
    kept={}
    alternatives=[]
    for N,h,m,f,W,A,U,star in data:
        d=W[0]
        D=f[0]
        key0=key(N)
        by[0].add(key0)
        S=[]
        for p in (2,3):
            raw=set(rotate(p,N,h,m,f,W,A,U))
            ref=set(orig.rotations(p,N,h,m,f,W,A,U))
            assert raw==ref,(D,p,len(raw),len(ref),list(ref-raw)[:1])
            rank[p]+=len(raw)
            if raw:by[p].add(key0)
            S.append(raw)
        for V,Z in product(*S):
            v=tests(A,V,Z,D,m)
            for mask in range(16):
                if all(a or not mask>>i&1 for i,a in enumerate(v)):
                    triples[mask]+=1
                    by[mask+10].add(key0)
            if all(v):kept[key0]=(N,W[0],D,star,f,m,W)
    print('All second and third forms',rank)
    print('Tables with S, S+V, S+U, both, all four PSD conditions',*[len(by[z]) for z in (0,2,3,10,25)])
    print('Triples before and after',triples[0],triples[15])
    print('With PSD subsets (mask, tables, triples)',[(z,len(by[z+10]),triples[z]) for z in range(16)])
    assert rank=={2:570,3:451} and [len(by[z+10]) for z in (7,11,13,14)]==[24,26,19,19]
    assert (len(kept),triples[0],triples[15])==(18,1145,91)
    models={k:number(N) for k,(N,d,D,s,f,m,W) in kept.items()}
    ids=[b[0] for b in models.values() if b]
    print('Catalogue by 343 entries',sorted(ids))
    assert sorted(ids)==[3,4,5,6,15,19,22,25,26,27,28]
    for k,(N,d,D,star,F,M,W) in kept.items():
        if models[k]:continue
        sd=sum(i==star[i] for i in I)
        alternatives.append((D,sd))
        if D in [96,112,160]:
            assert d.count(1)==2 and F.count(D)==1
            g=d.index(1,1)
            perm=[r.index(1) for r in N[g]]
            fix=[d[i] for i in I if i<perm[i]]
            free=[d[i]//2 for i in I if perm[i]==i for _ in range(2)]
            assert all(d[i]%2==0 for i in I if perm[i]==i)
            h,l={96:(3,5),112:(7,1),160:(5,3)}[D]
            assert sorted(fix+free)==[1]*h+[h]*l and sorted(fix)==[1,h]
        else:
            n,b,a,k={136:(5,8,8,2),156:(6,12,12,1)}[D]
            ids=sorted(I,key=lambda j:d[j])[:n]
            assert dot([d[i] for i in ids],[d[i] for i in ids])==b and min(d[i] for i in I if i not in ids)>=a
            assert any(set(v)==set(ids) for v in subrings(N,star)) and any(d[i]>1 for i in ids)
            small=[i for i,f in enumerate(F) if i and (D//f)**2<=D]
            assert sum(M[i] for i in small)==k and all(D==F[i]*a for i in small)
            assert all(W[i][j]==M[i]*d[j] for i in small for j in ids)
    print('Unmatched (D, self-duals)',sorted(alternatives))
    assert sorted(alternatives)==[(96,7),(112,5),(112,7),(136,7),(156,5),(160,5),(160,7)]
if __name__=='__main__':final(list(recover(run(start()))))
