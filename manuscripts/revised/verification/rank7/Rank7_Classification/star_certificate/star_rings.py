"""Check the fifteen-simple ring, its five-vertex action and the dual products."""
from itertools import product
from math import isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

def check_action():
    G=range(4);star=range(5);idx=range(15)
    f=(0,2,3,1)
    def chi(g,h):return (-1)**((g&h).bit_count())
    def productperm(g,h):return tuple(h[g[i]] for i in G)
    def invert(g):return tuple(g.index(i) for i in G)
    def poh(v):return tuple(f[f[i]]^v for i in G)
    for g,h in product(G,repeat=2):assert chi(f[f[g]],f[f[h]])==chi(g,f[h])
    for t in G:
        for i,j in product(G,repeat=2):
            assert (j==poh(t)[i])==all(chi(g,i^f[j])==chi(g,f[t]) for g in G)
    K=list(G);P=list(range(4,8));Q=list(range(8,12));V,W,Z=12,13,14
    A=[tuple(i^j for i in G) for j in G]+list(map(poh,G))+[invert(poh(t)) for t in G]
    assert len(set(A))==12 and all(productperm(g,h) in A for g,h in product(A,repeat=2))
    def dual(i):
        return A.index(invert(A[i])) if i<12 else i
    def sw(i):return {V:W,W:V,Z:Z}.get(i,i)
    def prod(i,j):
        if i<12 and j<12:
            g=A.index(productperm(A[i],A[j]))
            return [g]+([] if min(i,j)<4 else [Z]+([V if i in P else W] if g in K else []))
        if j<12:return [dual(v) for v in prod(dual(j),dual(i))]
        if i in K:return [j]
        if i in P:
            if j==W:return [V]+P
            if j==V:return [Z]
            return [W]+P+Q+[Z]*4
        if i in Q:
            if j==V:return [W]+Q
            if j==W:return [Z]
            return [V]+P+Q+[Z]*4
        if i==j:
            if i==Z:return K+[V,W]*4+(P+Q)*4+[Z]*20
            return K+[i]*4
        if j==Z:return (Q if i==V else P)+[Z]*4
        if i==Z:return (P if j==V else Q)+[Z]*4
        return P if i==V else Q
    def triple(i):
        return (1,int(i>=4)) if i<12 else (4,5) if i==Z else (0,1)
    def entry(i,x,y):
        m,n=triple(i)
        if x==4 or y==4:return m+4*n if x==y else n
        return int(A[i][x]==y) if i<12 else int(i==Z)
    T=[[[entry(i,x,y) for y in star] for x in star] for i in idx]
    C=[[prod(i,j) for j in idx] for i in idx]
    M=[[[C[i][j].count(k) for k in idx] for j in idx] for i in idx]
    for i,j,k in product(idx,repeat=3):
        assert M[i][j][k]==M[dual(i)][k][j]==M[k][dual(j)][i]
        assert all(sum(M[l][k][s] for l in C[i][j])==sum(M[i][l][s] for l in C[j][k]) for s in idx)
    for i,j,x,y in product(idx,idx,star,star):
        assert sum(T[i][x][l]*T[j][l][y] for l in star)==sum(T[l][x][y] for l in C[i][j])
    assert [i for i in idx if M[4][4][i]]==[8,Z]
    print('Associative fifteen-simple table, exact star matrices, and trivalent condition passed.')
    def sig(x,y):
        if x==4 or y==4:
            return (1,3,4) if x==y else (0,0,1)
        return (1,0,0) if x==y else (0,1,0)
    gram=[[4,1,7],[1,2,7],[7,7,35]]
    for i,j,k,l in product(star,repeat=4):
        assert sum(T[x][i][k]*T[x][j][l] for x in idx)==sum(a*b*gram[r][s] for r,a in enumerate(sig(i,j)) for s,b in enumerate(sig(k,l)))
    def parts(n,m=1):
        if n==0:yield ()
        for u in range(m,isqrt(n)+1):
            for p in parts(n-u*u,u):yield (u,)+p
    profiles=[]
    for t in range(8):
        for b in range((7-t)//2+1):
            c=7-t-b
            r=35-t*t-(7-t)**2-b*b-c*c-2
            if r<0:continue
            for p in parts(r):profiles.append((t,b,c,(1,1)+p))
    print('Gram and profiles:',profiles)
    assert profiles==[(3,2,2,(1,1)),(4,1,2,(1,1,1,1,1)),(5,0,2,(1,1)),(5,1,1,(1,1,1,1))]

VERTICES=range(7)
GRAPH = (
    (0, 0, 0, 1, 0, 0, 0),
    (0, 1, 0, 0, 0, 1, 1),
    (0, 0, 1, 0, 0, 1, 1),
    (0, 0, 0, 0, 1, 1, 0),
    (1, 0, 0, 0, 0, 0, 1),
    (0, 1, 1, 0, 1, 1, 2),
    (0, 1, 1, 1, 0, 2, 2),
)

def products():
    """Recover multiplication from the action of Y and the dual pair at 1,2."""
    def mm(A,B):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
    def combine(*terms):
        return [[sum(c*M[i][j] for c,M in terms) for j in VERTICES] for i in VERTICES]
    def half(x):
        assert all(v%2==0 for v in x)
        return [v//2 for v in x]
    I = [[int(i==j) for j in VERTICES] for i in VERTICES]
    Y,Z = list(map(list,GRAPH)),list(map(list,zip(*GRAPH)))
    S = combine((1,mm(Y,Y)),(-1,Z))
    T = combine((1,mm(Y,Z)),(-1,I))
    L = combine((1,mm(S,Y)),(-1,Z),(-1,S),(-2,T))
    known = [I,L,None,Y,Z,S,T]
    # Right products of eta=X-X* with 1,L,Y,Y*,S,T.
    Q = [[x-y for x,y in zip(M[1],M[2])] if M else None for M in known]
    # <eta^2,b>=-<eta,eta b>, and each entry on the pair occurs half
    # as often as the inner product with L=X+X*.
    square = [row[2]-row[1] if row else None for row in Q]
    square[1],square[2] = half([square[1]]*2)
    assert square == [-2,1,1,-2,-2,0,0]
    Q[1],Q[2] = (half([a+e*b for a,b in zip(Q[1],square)]) for e in (1,-1))
    X,Xs = ([half(row) for row in combine((1,L),(e,Q))] for e in (1,-1))
    N = [I,X,Xs,Y,Z,S,T]
    assert Xs == list(map(list,zip(*X)))
    for i,A in enumerate(N):
        assert A[0]==I[i]
        for j,B in enumerate(N):
            assert A[j]==B[i] and min(A[j])>=0
            assert mm(A,B)==combine(*zip(A[j],N))
    assert max(x for M in N for row in M for x in row)==N[6][6][6]==10
    return N




if __name__=='__main__':
    check_action()
    N=products()
    print('All 343 coefficients of the dual, maximum',N[6][6][6])
