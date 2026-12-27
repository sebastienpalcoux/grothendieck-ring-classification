"""Reconstruct fusion rules and both incidences from a connected algebra 1+Z.

Input is the multiplication in its ambient corner, plus the trace tests
performed in GP.  No list of candidate dual categories or ranks is used.
Python 3.10 or later, standard library.  All linear algebra is exact.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import chain, product
from math import isqrt, lcm


def require(test, msg):
    if not test:
        raise ValueError(msg)


def tr(A):
    return list(zip(*A))


def dot(x, y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def linear(c, rows):
    return tuple(dot(c,t) for t in zip(*rows))


def mul(A, B):
    cols=tr(B)
    return [tuple(dot(row,col) for col in cols) for row in A]


def flat(A):
    return tuple(chain.from_iterable(A))


def unit(n):
    return [tuple(int(i==j) for i in range(n)) for j in range(n)]


def indices(A):
    return range(len(A))


def reduction(A):
    """Return RREF, pivot columns, and the row transformation."""
    n=len(A)
    B=[list(row)+list(e) for row,e in zip(A,unit(n))]
    piv=[]
    for j in indices(A[0]):
        k=len(piv)
        i=next((i for i in range(k,n) if B[i][j]),None)
        if i is None:
            continue
        B[k],B[i]=B[i],B[k]
        B[k]=[Q(x,B[k][j]) for x in B[k]]
        for i in range(n):
            if i!=k and B[i][j]:
                B[i]=[x-B[i][j]*y for x,y in zip(B[i],B[k])]
        piv.append(j)
        if len(piv)==n:
            break
    return [v[:-n] for v in B],piv,[v[-n:] for v in B]


def inverse(A):
    _,p,R=reduction(A)
    require(len(A)==len(A[0])==len(p),'expected invertible matrix')
    return R


def clear(x):
    d=lcm(*(t.denominator for t in x))
    return tuple(int(t*d) for t in x),d


def partitions(q, top):
    if q==0:
        yield ()
    for a in range(min(isqrt(q),top),0,-1):
        for w in partitions(q-a*a,a):
            yield (a,)+w


def gram(G):
    """All nonnegative integral factorizations with no zero columns,
    modulo column permutations. Dependent rows are recovered by projection.
    """
    order=sorted(indices(G),key=lambda i:(G[i][i],i))
    piv=[order[i] for i in reduction([[row[t] for t in order] for row in G])[1]]
    part=[[G[i][j] for j in piv] for i in piv]
    P=inverse(part)
    projections=[clear(linear([row[j] for j in piv],P)) for row in G]
    def lift(H):
        A=[]
        for v,d in projections:
            w=linear(v,H)
            if any(t<0 or t%d for t in w):
                return
            A.append(tuple(t//d for t in w))
        if mul(A,tr(A))==list(map(tuple,G)):
            yield A
    def rows(H):
        i=len(H)
        if i==len(piv):
            yield from lift(H)
            return
        old=tr(H)
        # Fixed prefix columns are filled in their order of creation.
        # Equal ones remain interchangeable. New columns have zero prefix.
        suffix=[[sum(a*a for a in v[t:]) for v in H] for t in range(len(old)+1)]
        def fill(row,q,ip):
            j=len(row)
            if any(b*b>q*c for b,c in zip(ip,suffix[j])):
                return
            if j==len(old):
                for add in partitions(q,isqrt(q)):
                    yield from rows([r+(0,)*len(add) for r in H]+[row+add])
                return
            col=old[j]
            top=min([isqrt(q)]+[b//a for a,b in zip(col,ip) if a])
            if j and col==old[j-1]:
                top=min(top,row[-1])
            for a in range(top,-1,-1):
                yield from fill(row+(a,),q-a*a,
                                tuple(b-a*c for b,c in zip(ip,col)))
        yield from fill((),part[i][i],part[i][:i])
    yield from rows([])


def star(N):
    return [next(j for j,x in enumerate(row) if x[0]) for row in N]


def left_actions(N,B):
    """All left actions H_i extending the action on the free objects."""
    m=len(B[0])
    I=range(m)
    R,p,_=reduction(B)
    free=list(set(I)-set(p))
    require(len(free)<=1,'this extension step uses corank at most one')
    u=[0]*m
    if free:
        k,=free
        u[k]=1
        for i,h in enumerate(p):
            u[h]=-R[i][k]
    T=[[a*b for a in u] for b in u]
    J=mul(tr(B),B)
    P=mul(inverse([[J[i][j]+T[i][j] for j in I] for i in I]),tr(B))
    def lifts(X):
        L=mul(P,mul(X,B))
        # The orthogonal complement is invariant by adjoint closure.
        # Its scalar is fixed by the (k,k) entry (u[k]=1).
        # The diagonal of a nonnegative matrix is bounded by its
        # spectral radius, here at most the largest row sum of X.
        for a in (range(1+max(map(sum,X))) if free else [0]):
            b=a-L[k][k] if free else 0
            M=[[L[i][j]+b*T[i][j] for j in I] for i in I]
            if all(x>=0 and x.denominator==1 for x in flat(M)):
                yield [tuple(map(int,row)) for row in M]
    choices=[list(lifts(A)) for A in N]
    choices[0]=[unit(m)]
    du=star(N)
    # Check each product as soon as all matrices occurring in it are set.
    tests=[[] for _ in N]
    for i,j in product(indices(N),repeat=2):
        support=[k for k,a in enumerate(N[i][j]) if a]
        tests[max(i,j,*support)].append((i,j))
    def extend(H):
        i=len(H)
        if i==len(N):
            require(all(mul(B,h)==mul(x,B) for h,x in zip(H,N)),'free action')
            yield H
            return
        for x in choices[i]:
            L=H+[x]
            if du[i]<=i and tr(x)!=L[du[i]]:
                continue
            if all(flat(mul(L[b],L[a]))==linear(N[a][b][:i+1],list(map(flat,L)))
                   for a,b in tests[i]):
                yield from extend(L)
    yield from extend([])


def right_actions(H):
    """Compute R_(mn,pq)=<bar m n,bar p q>. Split off the unit and
    the other constituent of bar m0 m0 before factoring."""
    m=len(H[0])
    pairs=list(product(range(m),repeat=2))
    R=[[sum(x[i][k]*x[j][l] for x in H) for k,l in pairs] for i,j in pairs]
    u=flat(unit(m))
    v=tuple(a-b for a,b in zip(R[0],u))
    require(R[0][0]==2 and min(v)>=0,'root decomposition')
    G=[[a-u[i]*u[j]-v[i]*v[j] for j,a in enumerate(r)] for i,r in enumerate(R)]
    for M in gram(G):
        K=[[w[t:t+m] for t in range(0,m*m,m)] for w in [u,v]+tr(M)]
        require(all(mul(x,y)==mul(y,x) for x in H for y in K),'commuting actions')
        yield K


def signs_and_duals(K):
    """Pair transposed matrices and assign signs at all fixed points."""
    def rec(s,d):
        i=next((i for i,x in enumerate(d) if x is None),None)
        if i is None:
            yield s,d
            return
        if K[i]==tr(K[i]):
            for a in ([1] if any(v[j]%2 for j,v in enumerate(K[i])) else [1,-1]):
                yield from rec(s[:i]+[a]+s[i+1:],d[:i]+[i]+d[i+1:])
        if i<2:
            return  # the unit and other root constituent are self-dual
        for j in range(i+1,len(K)):
            if d[j] is None and K[i]==tr(K[j]):
                q=d.copy()
                q[i],q[j]=j,i
                yield from rec(s,q)
    yield from rec([0]*len(K),[None]*len(K))


def pivotal(N,H,K):
    """Simultaneous rotation and parity for all simple odd arrows."""
    dual=star(N)
    A=[[tuple(row) for row in x] for x in N]
    # The signs on the input use its actual involution. In particular the
    # second label can be assigned directly from the fusion table.
    opt=[]
    for i,x in enumerate(A):
        if dual[i]!=i:
            opt.append([0])
        elif any(t[j]%2 for y in (x,H[i]) for j,t in enumerate(y)):
            opt.append([1])
        else:
            opt.append([1,-1])
    matH=list(map(flat,H))
    matK=list(map(flat,K))
    targets=[(s,linear(s,matH)) for s in product(*opt)]
    for t,d in signs_and_duals(K):
        J=linear(t,matK)
        for s,G in targets:
            if G!=J:
                continue
            if any(dot(a,b)%2 for i in indices(s) for j in indices(t)
                   if s[i]*t[j]==-1 for a,b in zip(H[i],K[j])):
                continue
            yield s,t,d


def restriction(B,K):
    return mul(B,tr([x[0] for x in K]))


def trace_test(case,M):
    # The squared commutator trace on Hom(F_h,F_j) is M[j,b]/M[h,b]
    # times that on End(F_h) for the sole repeated block b.
    if case=='Q17N':
        return True
    h,j,num,den=(3,9,3,2) if case=='Q10R' else (1,4,1,1)
    rep=[i for i,x in enumerate(M[h]) if x>=2]
    if not rep:
        return False
    require(len(rep)==1 and M[h][rep[0]]==2,'single repeated constituent')
    b,=rep
    return M[j][b]*den==M[h][b]*num


def product_law(K,d):
    """Solve sum n_l (delta_l0,K_l) = (delta_(i,j*),K_i K_j)
    with all n_l nonnegative integers.  At most two free coordinates.
    """
    rows=[(int(j==0),)+flat(k) for j,k in enumerate(K)]
    P=reduction(tr(rows))[1]
    F=[i for i in indices(K) if i not in P]
    J=reduction([rows[i] for i in P])[1]
    inv=inverse([[rows[i][j] for j in J] for i in P])
    def projected(x):
        return linear([x[j] for j in J],inv)
    offsets=[tuple(-a for a in projected(rows[i])) for i in F]
    def row(i,j):
        target=(int(i==d[j]),)+flat(mul(K[i],K[j]))
        bounds=[min(x//a for x,a in zip(target,rows[i]) if a) for i in F]
        parts=[clear(projected(target))]+[clear(r) for r in offsets]
        den=lcm(*(b for _,b in parts))
        A=[[t*(den//b) for t in w] for w,b in parts]
        for free in product(*(range(b+1) for b in bounds)):
            w=linear((1,)+free,A)
            if any(t<0 or t%den for t in w):
                continue
            r=[0]*len(K)
            for p,t in zip(P,w):
                r[p]=t//den
            for f,t in zip(F,free):
                r[f]=t
            if linear(r,rows)==target:
                yield r
    return row,len(F)


def orbit(i,j,k,d):
    return min((i,j,k),(j,k,i),(k,i,j),(d[k],d[j],d[i]),
               (d[j],d[i],d[k]),(d[i],d[k],d[j]))


def tables(K,d,counts):
    """Each product fixes a set of entries of T_ijk = [ij:k*].
    Extend compatible rows and impose associativity at the end."""
    I=indices(K)
    row,defect=product_law(K,d)
    counts['free']=defect
    conditions=[]
    for i,j in product(I,repeat=2):
        tags=[orbit(i,j,d[k],d) for k in I]
        options=[]
        for r in row(i,j):
            w=dict(zip(tags,r))
            if all(w[t]==a for t,a in zip(tags,r)):
                options.append(w)
        if not options:
            return
        conditions.append(options)

    def search(assigned,conditions):
        # A shortest remaining row cuts down subsequent domains.
        todo=[]
        for opts in conditions:
            ok=[w for w in opts if all(assigned.get(k,a)==a for k,a in w.items())]
            if not ok:
                return
            if len(ok)==1:
                assigned.update(ok[0])
            else:
                todo.append(ok)
        if todo:
            j=min(range(len(todo)),key=lambda i:len(todo[i]))
            for w in todo.pop(j):
                yield from search({**assigned,**w},todo)
            return
        counts['consistent']+=1
        N=[[tuple(assigned[orbit(i,j,d[k],d)] for k in I) for j in I] for i in I]
        if N[0]!=unit(len(K)) or [t[0] for t in N]!=unit(len(K)):
            return
        L=list(map(flat,N))
        if all(flat(mul(N[j],N[i]))==linear(N[i][j],L) for i,j in product(I,repeat=2)):
            counts['associative']+=1
            yield N
    yield from search({},conditions)


def casimir(N):
    """In the commutative case this has eigenvalues the formal codegrees."""
    return [linear([1]*len(N),[r[i] for r in [mul(tr(t),t) for t in N]]) for i in indices(N)]


def charpoly(A):
    n=len(A)
    P=unit(n)
    t=[0]
    c=[1]
    for i in range(1,n+1):
        P=mul(P,A)
        t.append(sum(x[j] for j,x in enumerate(P)))
        b=-dot(c,t[:0:-1])
        require(b%i==0,'Newton identities')
        c.append(b//i)
    return tuple(c)


def polynomial(*factors):
    out=[1]
    for v in factors:
        z=[0]*(len(out)+len(v)-1)
        for i,a in enumerate(out):
            for j,b in enumerate(v):
                z[i+j]+=a*b
        out=z
    return tuple(out)


def codegrees(N,counts):
    require(all(N[i][j]==N[j][i] for i in indices(N) for j in indices(N)),
            'commutativity for the codegree test')
    P=charpoly(casimir(N))
    known=([1,-4680,16848],[1,-4],[1,-36],[1,-9],[1,-9])
    for key,extra in [('five',[1,-50,225]),('quadratic',[1,-26,117]),('nine',[1,-18,81])]:
        if P==polynomial(*known,extra):
            counts[key]+=1
            return key=='nine'
    raise ValueError(('unaccounted polynomial',P))


def permute(N,order):
    return [[tuple(N[i][j][k] for k in order) for j in order] for i in order]


def incidence(B):
    return ' '.join(''.join(str(j)*a for j,a in enumerate(row)) for row in B)


def solve(name,N,z):
    """Return all completions. The final orders only label the answers."""
    I=indices(N)
    N=[[tuple(r) for r in x] for x in N]
    G=[[int(i==j)+N[i][z][j] for j in I] for i in I]
    counts=Counter()
    ranks=[]
    results=[]
    for A in gram(G):
        B=tr(sorted(tr(A),reverse=True))
        ranks.append(len(B[0]))
        for H in left_actions(N,B):
            counts['left']+=1
            for K in right_actions(H):
                counts['right']+=1
                M=restriction(B,K)
                for s,t,d in pivotal(N,H,K):
                    counts['pivotal']+=1
                    if not trace_test(name,M):
                        continue
                    counts['trace']+=1
                    for Y in tables(K,d,counts):
                        if name=='Q10R' and not codegrees(Y,counts):
                            continue
                        counts['answer']+=1
                        results.append((B,H,K,M,Y,s,t))
    return ranks,dict(counts),results


def label(name,N):
    """Reindex the computed answer for the printed tables; don't assume
    equality of the two outcomes before testing it."""
    z={'Q10R':8,'Q17N':7,'S3':6}[name]
    ranks,counts,out=solve(name,N,z)
    require(len(out)==(2 if name=='S3' else 1),'number of surviving tables')
    if name=='S3':
        require(all(tuple(o[5])==(1,1,0,0,0,0,1,1) for o in out),
                'S5 signs for every surviving action')
        out.sort(key=lambda v:-v[0][6][1])
        L,R=out
        p=[0,1,3,2,5,4,6,7]
        q=[0,2,1,4,3,5]
        require(permute(N,p)==[list(map(tuple,x)) for x in N],'input duality')
        require(all(L[0][a][m]==R[0][p[a]][q[m]]
                    for a in range(8) for m in range(6)),'relabel B')
        for k,e in [(1,p),(2,list(range(8)))]:
            require(all(L[k][a][i][j]==R[k][e[a]][q[i]][q[j]]
                        for a in range(8) for i,j in product(range(6),repeat=2)),
                    'relabel action')
        require(L[4]==R[4],'relabel tensor')
    B,H,K,M,Y,s,t=out[0]
    order={'Q10R':[0,7,1,5,6,2,3,4],'Q17N':[0,7,5,6,3,2,1,4],
           'S3':[0,3,4,2,7,6,1,5]}[name]
    require(sorted(order)==list(indices(K)),'dual basis labels')
    Y=permute(Y,order)
    K=[K[j] for j in order]
    t=[t[j] for j in order]
    # m0*y gives the transpose label in the other shading.
    D=[tuple(row[0] for row in k) for k in K]
    M=restriction(B,K)
    require(M==mul(B,tr([D[k] for k in star(Y)])),'two-step restrictions')
    require(all(flat(mul(K[i],K[j]))==linear(Y[i][j],list(map(flat,K)))
                for i,j in product(indices(K),repeat=2)),'right multiplication')
    data=dict(z=z,odd_ranks=ranks,counts=counts,B=B,D=D,H=H,K=K,
              restrictions=M,input_signs=s,output_signs=t)
    return [[list(row) for row in x] for x in Y],data
