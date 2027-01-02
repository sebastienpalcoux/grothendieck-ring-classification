"""§6. Check all profiles with and without local divisibility.
Enumerate pairs by rows of the restriction arrays; the two row sums
and the orthogonality bounds are imposed directly. No use of the
column-by-column recursion in strict.py.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from integral_moments import *
import strict as target
from itertools import combinations_with_replacement
def types(M,r):
    for a in combinations_with_replacement(range(1,isqrt(M)+1),r):
        u,v=divmod(M,dot(a,a))
        if u>1 and not v and sw.sf(u)==u:yield u,a
def act(d,R,s,a):
    if len(a)==1:
        yield None
        return
    I=range(len(d))
    # Symmetric 2 by 2 matrices with fixed positive eigenvector.
    rows=[]
    x,y=a
    for q in d:
        opts=[]
        for e in range(q+1):
            r,u=divmod((q-e)*x,y)
            if u:continue
            h,v=divmod(q*y-r*x,y)
            if v or h<0:continue
            if e*q>s*x*x or h*q>s*y*y or r*q>s*x*y:continue
            opts.append((e,r,h))
        rows.append(opts)
    def mul(A,B):
        e,r,h=A
        u,v,w=B
        return e*u+r*v,e*v+r*w,r*v+h*w
    for M in product(*rows):
        if M[0]!=(1,0,1) or not any(u[1] for u in M):continue
        if all(tuple(dot(b,R[i][j]) for b in zip(*M))==mul(M[i],M[j]) for i,j in product(I,repeat=2)):
            yield tuple(e+h-q for (e,r,h),q in zip(M,d))
@cache
def fill(total,q,rest,later):
    # The residual of each column must admit a partition by the
    # dimensions of the remaining coordinates. This imposes no order.
    def can(U):
        a={0}
        for r in later:
            a={j+r*x for j in a for x in range((U-j)//r+1)}
        return U in a
    if not rest:return [()] if total==0 else []
    return [(i,)+u for i in range(1+min(total,rest[0]//q)) if can(rest[0]-i*q)
            for u in fill(total-i,q,rest[1:],later)]
def pairs(d,R,lam):
    N=dot(d,d)
    n=len(d)
    I=range(n)
    # G from FI and Casimir. Obtain its spectrum by determinant and
    # evaluating the characteristic polynomial at its candidate roots.
    G=orig.casimir(R)
    K=[[d[i]*d[j]+(lam[i]*lam[j] if lam else 0) for j in I] for i in I]
    seq=charpoly(G)
    dim=[]
    for c in sw.divs(N):
        a=seq
        while a and not sum(x*c**k for k,x in enumerate(a)):
            dim.append(N//c)
            a=tuple((j+1)*x for j,x in enumerate(a[1:]))
    assert len(dim)==n and sum(dim)==N
    dim.remove(1)
    for fixed in (sorted(set(dim)) if lam else [None]):
        ds=sorted(dim)
        if fixed is not None:ds.remove(fixed)
        b=len(ds)
        B=tuple(([fixed] if lam else [])+ds+ds)
        P=(0,) if lam else ()
        e=int(bool(lam))
        P+=tuple(range(b+e,2*b+e))+tuple(range(e,b+e))
        equal=[(x,x+1) for x in range(e,e+b-1) if B[x]==B[x+1]]
        init=(1,)*(n-1)+(0,)*b
        assert len(B)==len(init)
        # Remove the vacuum and chosen columns. Row 0 vanishes.
        def visit(i,rest,rows,ties):
            if i==n:
                if any(rest):return
                p=[[dot(u,v) for v in rows] for u in rows]
                s=[[dot(u,[v[j] for j in P]) for v in rows] for u in rows]
                for sign in (-1,1):
                    Z=[[(G[i][j]-p[i][j])+sign*(K[i][j]-s[i][j]) for j in range(1,n)] for i in range(1,n)]
                    if not positive(Z):return
                yield rows
                return
            q=d[i]
            L=N*q*(q+1)//(3*q+1) if R[i][i][0] else N*q//3
            # first sum is fixed by G_0i; second by K_0i.
            for x in fill(G[0][i],q,rest[:n-1],tuple(d[i+1:])):
                if any(x[k]>x[l] for k,l in ties):continue
                if dot(x,x)>G[i][i] or dot(B[:n-1],x)>L:continue
                u=K[0][i]-sum(x[:e])
                if u<0:continue
                for y in fill(u,q,rest[n-1:],tuple(d[i+1:])):
                    z=x+y
                    if dot(B,z)>L:continue
                    t=tuple(z[j] for j in P)
                    g=G[i][i]-dot(z,z)
                    k=K[i][i]-dot(z,t)
                    if not g>=k>=0:continue
                    if any(dot(w,z)>G[i][j] or dot(w,t)>K[i][j] for j,w in enumerate(rows)):continue
                    yield from visit(i+1,tuple(a-q*b for a,b in zip(rest,z)),rows+[z],[(j,k) for j,k in ties if z[j]==z[k]])
        yield from visit(1,tuple(x-y for x,y in zip(B,init)),[init],equal)
def build(d,R,s,a,lam):
    n=len(d)
    I=range(n)
    m=len(a)
    A=range(m)
    B=dot(a,a)
    M=[[[q*(i==j) if lam is None else lam[x]*(i==j)+(q-lam[x])*a[i]*a[j]//B
         for j in A] for i in A] for x,q in enumerate(d)]
    for P in permutations(A):
        T=[[[0]*7 for j in range(7)] for i in range(7)]
        for i,j in product(I,repeat=2):T[i][j][:n]=R[i][j]
        for i,x,y in product(I,A,A):
            T[x+n][i][y+n]=T[i][x+n][y+n]=M[i][x][y]
            T[x+n][y+n][i]=M[i][x][P[y]]
        assert all(sum(T[i][j][u]*T[u][k][l]-T[i][u][l]*T[j][k][u] for u in range(7))==0
                   for i,j,k,l in product(range(7),repeat=4))
        yield T
def exercise():
    data=json.loads((sw.BASE/'checks'/'lower.json').read_text())
    count=Counter()
    kept=[]
    for name,(d,R) in data.items():
        n=len(d)
        N=dot(d,d)
        if not all(R[i][j]==R[j][i] for i,j in product(range(n),repeat=2)):
            assert name=='6.1.14' and d==[1]*6
            continue
        specs=sorted(types(N,7-n))
        assert specs==sorted(target.choices(N,7-n))
        for s,a in specs:
            count['profiles']+=1
            bps=all(not N*N%(s*x*x) for x in a)
            assert bps==all(not 4*N*N%(s*x*x) for x in a)
            if not bps:
                assert a==(1,3) and (N,s) in [(20,2),(60,6)]
                assert max(d)<9
                print('Global obstruction',Q(4*N*N,s*9))
            count['BPS']+=int(bps)
            ms=list(act(d,R,s,a))
            assert sorted(ms)==sorted(target.actions(d,R,s,a))
            if not bps:
                print('Excluded by local condition',name,N,s,a,'actions without that condition',len(ms))
                assert not ms
            for l in ms:
                count['actions']+=1
                t=next(pairs(d,R,l),None)
                assert bool(t)==bool(target.pair(d,R,l)),(name,s,a,l,t)
                if t:
                    count['paired']+=1
                    ns=[]
                    for T in build(d,R,s,a,l):
                        nr,p=number(T)
                        ns.append(nr)
                        kept.append(nr)
                    print('Match',name,s,a,l,'rows',ns)
    print('Strict weak integrality',count,'rings',sorted(kept))
    assert count==Counter(profiles=19,BPS=17,actions=18,paired=4)
    assert sorted(kept)==[2,10,11,16,17]
if __name__=='__main__':exercise()
