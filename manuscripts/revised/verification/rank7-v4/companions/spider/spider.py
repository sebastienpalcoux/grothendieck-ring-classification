"""Exact certificate for the seven-vertex A2 spider construction.

Run with python3 -B -S spider.py (standard library, Python 3.9 or newer).
There are no input files. Positivity and transport are checked in characteristic
zero. Only the local isolation test uses a split place at 71.

Coordinates are in the basis 1,s,h,sh,v,sv,hv,shv with s^2=2,
h^2=4s-5 and v^2=-7. Complex conjugation fixes s,h and negates v.
Paths are tuples of edge numbers in lexicographic (tail,head,index) order.
An entry U[output,input] is stored during interpolation under input+output.
"""

from fractions import Fraction
from functools import cache
from itertools import product
from math import lcm

if not __debug__:
    raise RuntimeError("Run this certificate with assertions enabled.")


def lin(a,b=0):
    return (Fraction(a),Fraction(b)) + (Fraction(0),)*6


ZERO, ONE = lin(0), lin(1)


def conj(x):
    return x[:4]+tuple(-c for c in x[4:])


def scale(x,k):
    return tuple(c*k for c in x)


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def four(a,b):
    x,y,z,t=a
    X,Y,Z,T=b
    l=z*Z+2*t*T
    m=z*T+t*Z
    return (x*X+2*y*Y-5*l+8*m,x*Y+y*X+4*l-5*m,
            x*Z+z*X+2*(y*T+t*Y),x*T+z*Y+y*Z+t*X)


def times(a,b):
    l=four(a[:4],b[:4])
    r=four(a[4:],b[4:])
    m=four(a[:4],b[4:])
    n=four(a[4:],b[:4])
    return tuple(x-7*y for x,y in zip(l,r))+tuple(x+y for x,y in zip(m,n))


@cache
def mul(x,y):
    # Use the same integer multiplication for field elements with denominators.
    a=lcm(*(z.denominator for z in x))
    b=lcm(*(z.denominator for z in y))
    return tuple(Fraction(z,a*b) for z in times(cleared(x,a),cleared(y,b)))


def prod(*args):
    x=ONE
    for y in args:
        x=mul(x,y)
    return x


VERTICES = range(7)
INDEX_PAIRS = tuple(product(VERTICES, repeat=2))
GRAPH = (
    (0, 0, 0, 1, 0, 0, 0),
    (0, 1, 0, 0, 0, 1, 1),
    (0, 0, 1, 0, 0, 1, 1),
    (0, 0, 0, 0, 1, 1, 0),
    (1, 0, 0, 0, 0, 0, 1),
    (0, 1, 1, 0, 1, 1, 2),
    (0, 1, 1, 1, 0, 2, 2),
)
WEIGHTS = (lin(1), lin(5, 4), lin(5, 4), lin(2, 2), lin(2, 2), lin(10, 6), lin(11, 8))
EDGES = [(a,b,j) for a,b in INDEX_PAIRS for j in range(GRAPH[a][b])]
BETWEEN = {(a,b): [i for i,(u,v,_) in enumerate(EDGES) if (u,v)==(a,b)] for a,b in INDEX_PAIRS}
# Order follows the rooted oriented tree, with no parallel edges.
TREE = [(0,3),(3,4),(3,5),(4,6),(5,1),(5,2)]
d = WEIGHTS[3]
delta = lin(1,1)


@cache
def paths(a,b,n):
    if n == 0:
        return [()] if a==b else []
    return [(e,)+p for j in VERTICES for e in BETWEEN[a,j] for p in paths(j,b,n-1)]


@cache
def reciprocal(x):
    z = mul(x,conj(x))
    zz = z[:2] + tuple(-u for u in z[2:4]) + z[4:]
    y = mul(z,zz)
    yy = lin(y[0],-y[1])
    norm = mul(y,yy)
    assert norm[0]!=0 and norm[1:]==ZERO[1:]
    return scale(prod(conj(x),zz,yy),1/norm[0])


def positive(x):
    """Check the real sign by taking norms down one quadratic at a time."""
    def sgn(a,b):
        if not b or a*b>=0:
            return 1 if a+b>0 else -1 if a+b<0 else 0
        return 1 if (a>0)==(a*a>2*b*b) else -1
    assert x[4:]==ZERO[4:]
    a,b,c,e = x[:4]
    r,t = sgn(a,b),sgn(c,e)
    if r*t>=0:
        return r+t>0
    y = mul(x,(a,b,-c,-e)+ZERO[4:])
    return r*sgn(*y[:2])>0


def total(values):
    z=[0]*8
    for v in values:
        for i,a in enumerate(v):
            z[i]+=a
    return tuple(z)


def cyclic(p):
    return min(p[j:]+p[:j] for j in range(len(p)))


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


# Section 4. Initial values and interpolation.
def pi(e):
    a,b,k=EDGES[e]
    t=(0,2,1,3,4,5,6)
    return BETWEEN[t[a],t[b]][k]


def seed55(known,v,zeta):
    # R=pi U at 55 is a reflection with a two-dimensional negative space.
    f=mul(sub(zeta,conj(zeta)),reciprocal(v))
    a=lin(Fraction(1,2),Fraction(3,4))
    gamma=mul(v,reciprocal(lin(-1,2)))
    p,q=mul(gamma,add(ONE,f)),mul(gamma,sub(f,ONE))
    assert mul(p,q)==ONE
    G=[mul(a,add(ONE,f)),mul(a,sub(ONE,f)),ONE,ONE,a,a,lin(1,Fraction(-1,2))]
    assert all(positive(x) for x in G)
    r=[ONE,ONE,ONE,ZERO,lin(-1,-1),ONE,ONE]
    s=[q,p,ONE,ZERO,ONE,lin(-1,-1),ONE]
    P=paths(5,5,2)
    # The sum and difference of r and s give orthogonal negative vectors.
    vectors=[]
    for sign in (1,-1):
        vector=[add(x,scale(y,sign)) for x,y in zip(r,s)]
        vectors.append((vector,prod(lin(8),a,lin(1-sign,1))))
    for i,(x,norm) in enumerate(vectors):
        for j,(y,_) in enumerate(vectors):
            assert total(prod(conj(w),z,b) for w,z,b in zip(x,y,G))==(norm if i==j else ZERO)
    for i,j in product(range(7),repeat=2):
        y=ONE if i==j else ZERO
        for x,norm in vectors:
            y=sub(y,prod(lin(2),x[i],conj(x[j]),G[j],reciprocal(norm)))
        known[P[j]+tuple(map(pi,P[i]))]=y


def elem(den,*nums):
    assert len(nums)==8
    return tuple(Fraction(t,den) for t in nums)


def tri(word):
    def idx(c):
        return int(c) if c.isdigit() else {'F':5,'S':6}[c]
    return cyclic(tuple(BETWEEN[idx(a),idx(b)][int(not a.isdigit())] for a,b in zip(word,word[1:]+word[:1])))


def seeds():
    # F,S denote a second edge leaving 5,6 respectively.
    # zeta + zeta^{-1} = 2-s with positive imaginary part.
    v=elem(1,0,0,0,0,1,0,0,0)
    zeta=elem(14,14,-7,0,0,0,0,2,3)
    assert add(zeta,reciprocal(zeta))==lin(2,-1)
    t=scale(sub(mul(lin(3,1),zeta),lin(1,1)),Fraction(1,2))
    z=scale(add(lin(10,6),mul(lin(0,2),t)),Fraction(1,4))
    known={}
    for w in '034 115 155 156 165 346 356 465 555 55S 5F6 5FS 566 5SS FS6'.split():
        known[tri(w)]=ONE
    for w in '3F6 4S5 556 56S 5S6 F66'.split():
        known[tri(w)]=ZERO
    for w,c in [('F6S',z),('FSS',t)]:
        known[tri(w)]=c
    known.update({cyclic(tuple(map(pi,k))):c for k,c in known.items()})
    assert len(known)==27
    seed55(known,v,zeta)
    # Five nontrivial boundary blocks, the others specified here are identities.
    u=lin(-1,1)
    a=lin(Fraction(5,4),-1)
    b=scale(sub(t,lin(1,Fraction(7,4))),Fraction(1,2))
    c=mul(sub(ONE,mul(a,a)),reciprocal(b))
    for i,j in INDEX_PAIRS:
        if not {0,3,4}&{i,j} or ({1,2}&{i,j} and i!=3):
            continue
        p=paths(i,j,2)
        m=[[ONE if f==e else ZERO for e in p] for f in p]
        if (i,j) in ((3,6),(6,4)):
            m[0][:2]=u,lin(2)
            m[1][:2]=u,scale(u,-1)
        elif (i,j)==(4,3):
            m=[[scale(u,Fraction(1,2)),lin(Fraction(1,2),1)],[lin(Fraction(1,2)),scale(u,Fraction(-1,2))]]
        elif (i,j) in ((4,6),(6,3)):
            m=[[a,b],[c,scale(a,-1)]]
        for f,row in zip(p,m):
            for e,value in zip(p,row):
                known[e+f]=value
    assert len(known)==123
    return known


def terms(x,y,r,h,dual=False):
    """Matrix entry of U_n from x h to r y, or of its proposed inverse."""
    if len(x)==1:
        key=tuple(map(pi,(r,y[0],x[0],h))) if dual else (x[0],h,r,y[0])
        yield (key,)
        return
    for t in BETWEEN[EDGES[x[0]][1],EDGES[y[0]][1]]:
        for a in terms(x[:1],y[:1],r,t,dual):
            for b in terms(x[1:],y[1:],t,h,dual):
                yield a+b


def relations():
    """The two trivalent cuts of equation (4.3), with all terms on the left."""
    nonempty=[k for k in INDEX_PAIRS if BETWEEN[k]]
    for k in (1,2):
        for (a,b),(i,j) in product(nonempty,repeat=2):
            for h,r,p,q in product(BETWEEN[a,b],BETWEEN[i,j],paths(a,i,k),paths(j,b,3-k)):
                row=[(WEIGHTS[b],(cyclic(p+x),)+z) for x in paths(i,a,3-k)
                     for z in terms(x,q,r,h)]
                row.extend((scale(WEIGHTS[a],-1),(cyclic(y+q),)+z) for y in paths(b,j,k)
                           for z in terms(p,y,h,r,True))
                if row:
                    yield row


def linear(row,known):
    r={}
    for c,mon in row:
        if any(known.get(t)==ZERO for t in mon):
            continue
        var=None
        for t in mon:
            if t in known:
                c=mul(c,known[t])
            elif var is None:
                var=t
            else:
                return None
        r[var]=add(r.get(var,ZERO),c)
    return {k:x for k,x in r.items() if x!=ZERO}


def hermitian56(known):
    # If R=pi U at 56 is self-adjoint for a diagonal metric, the
    # product around a triangle equals the conjugate reverse product.
    P=paths(5,6,2)
    def entry(i,j):
        return P[j]+tuple(map(pi,P[i]))
    def R(i,j):
        return known.get(entry(i,j))
    new={}
    for i,j in product(range(9),repeat=2):
        if R(i,j) is not None or R(j,i) is None:
            continue
        if R(j,i)==ZERO:
            new[entry(i,j)]=ZERO
            continue
        for k in range(9):
            if all(x not in (None,ZERO) for x in (R(j,k),R(k,i),R(i,k),R(k,j))):
                a=conj(prod(R(j,i),R(i,k),R(k,j)))
                new[entry(i,j)]=mul(a,reciprocal(mul(R(j,k),R(k,i))))
                break
    return new


def recover():
    """Substitute by rounds. Only one- and two-variable systems are solved."""
    known=seeds()
    rows=list(relations())
    increments=[]
    while len(known)<597:
        new={}
        def record(k,y):
            if k in new:
                assert new[k]==y
            new[k]=y
        pairs={}
        todo=[]
        for row in rows:
            if all(t in known for _,mon in row for t in mon):
                continue
            todo.append(row)
            r=linear(row,known)
            if not r:
                continue
            y=scale(r.pop(None,ZERO),-1)
            if len(r)==1:
                u,=r
                record(u,mul(y,reciprocal(r[u])))
            elif len(r)==2:
                u,v=sorted(r)
                a,b=r[u],r[v]
                c,d,z=pairs.setdefault((u,v),(a,b,y))
                det=sub(mul(a,d),mul(b,c))
                if det!=ZERO:
                    record(u,mul(sub(mul(y,d),mul(b,z)),reciprocal(det)))
                    record(v,mul(sub(mul(a,z),mul(y,c)),reciprocal(det)))
        known.update(new)
        extra=hermitian56(known)
        known.update(extra)
        rows=todo
        assert new or extra
        increments.append(len(new)+len(extra))
    assert increments==[36,46,15,25,29,13,13,23,30,36,30,80,38,12,48]
    print("New coordinates per round",increments)
    w={k:y for k,y in known.items() if len(k)==3}
    u={}
    for k in INDEX_PAIRS:
        p=paths(*k,2)
        u[k]=[[known[e+f] for e in p] for f in p]
    return w,u


def unitarize(U):
    # Check the proposed inverse by multiplication and collect metric ratios.
    ratios=[]
    swap=(0,2,1,3,4,5,6)
    for (a,b),B in U.items():
        P=paths(a,b,2)
        q=(swap[a],swap[b])
        idx=[paths(*q,2).index(tuple(map(pi,t))) for t in P]
        for k,(e,r) in enumerate(P):
            row=[U[q][idx[k]][j] for j in idx]
            for j,(u,f) in enumerate(P):
                assert total(mul(v,B[i][j]) for i,v in enumerate(row))==(ONE if j==k else ZERO)
                if B[j][k]==ZERO:
                    assert row[j]==ZERO
                else:
                    ratios.append(((pi(u),f,e,pi(r)),mul(row[j],reciprocal(conj(B[j][k])))))
    # Take the H-weight on an edge to be the Y-weight on its pi-image.
    m={BETWEEN[k][0]:ONE for k in TREE+[(5,5)]}
    while len(m)<len(EDGES):
        old=len(m)
        for p,q in ratios:
            pos={i:p[:2].count(i)-p[2:].count(i) for i in set(p) if i not in m}
            missing=[i for i in pos if pos[i]]
            if len(missing)!=1 or abs(pos[missing[0]])!=1:
                continue
            i,=missing
            w=lambda pair:prod(*(m.get(e,ONE) for e in pair))
            z=prod(q,w(p[2:]),reciprocal(w(p[:2])))
            m[i]=z if pos[i]==1 else reciprocal(z)
        assert len(m)>old
    assert all(positive(v) for v in m.values())
    for (i,j,k,l),q in ratios:
        assert mul(m[i],m[j])==prod(q,m[k],m[l])
    return m


# Use common denominators for the transfer calculation, hence integers throughout.
def cleared(x,L):
    q=tuple(v*L for v in x)
    assert all(v.denominator==1 for v in q)
    return tuple(v.numerator for v in q)


def traces(U):
    """The elementary transfer matrices have at most two rows and two columns."""
    L=lcm(*(v.denominator for B in U.values() for row in B for x in row for v in x))
    V={}
    for k,B in U.items():
        for i,(e,r) in enumerate(paths(*k,2)):
            for j,(h,f) in enumerate(paths(*k,2)):
                V[e,f,h,r]=cleared(B[j][i],L)
    M={}
    for e,(a,j,_) in enumerate(EDGES):
        for f,(b,k,_) in enumerate(EDGES):
            if BETWEEN[a,b] and BETWEEN[j,k]:
                M[e,f]=tuple(tuple(V[e,f,h,r] for r in BETWEEN[j,k]) for h in BETWEEN[a,b])
    # Cache two-step products. For a cyclic word keep only the trace.
    @cache
    def pair(i,j):
        if i not in M or j not in M:
            return None
        return tuple(tuple(total(times(x,y) for x,y in zip(row,col))
                           for col in zip(*M[j])) for row in M[i])
    def trace(x,y):
        first=pair((x[0],y[0]),(x[1],y[1]))
        if first is None:
            return None
        second=M.get((x[2],y[2])) if len(x)==3 else pair((x[2],y[2]),(x[3],y[3]))
        if second is None:
            return None
        return total(times(a,b) for row,col in zip(first,zip(*second)) for a,b in zip(row,col))
    return L,trace


def cells(n,mu,L,trace):
    loops={i:paths(i,i,n) for i in VERTICES}
    root,=loops[0]
    w={root:ONE}
    def integral(xs):
        l=lcm(*(a.denominator for x in xs for a in w[cyclic(x)]))
        return l*L**n, [(x,cleared(w[cyclic(x)],l)) for x in xs]
    def image(y,src):
        den,data=src
        coeff=total(times(t,a) for x,a in data if (t:=trace(x,y)) is not None)
        return tuple(Fraction(u,den) for u in coeff)
    # Generate one value on each cyclic orbit, propagating outwards along the tree.
    for a,b in TREE:
        src=integral(loops[a])
        for y in loops[b]:
            if cyclic(y) not in w:
                w[cyclic(y)]=prod(WEIGHTS[b],reciprocal(WEIGHTS[a]),image(y,src))
    assert len(w)=={3:43,4:145}[n]
    # Certify the eigenvalue at the norm bound. This implies full transport.
    for b in VERTICES:
        src=integral([x for a in VERTICES if BETWEEN[a,b] for x in loops[a]])
        for y in loops[b]:
            if cyclic(y)==y:
                assert image(y,src)==mul(d,w[y]),y
    root_norm=mul(d,delta) if n==3 else WEIGHTS[5]
    def weight(y):
        return prod(*(mu[e] for e in y))
    c=mul(root_norm,reciprocal(weight(root)))
    return {y:(x,prod(c,conj(x),weight(y))) for y,x in w.items()}


def construct():
    for A in (GRAPH,list(zip(*GRAPH))):
        for i,row in enumerate(A):
            assert total(scale(x,y) for x,y in zip(WEIGHTS,row))==mul(d,WEIGHTS[i])
    w,u=recover()
    mu=unitarize(u)
    L,trace=traces(u)
    W=cells(3,mu,L,trace)
    assert w=={p:x for p,(x,y) in W.items()}
    # Both stars on each of the two arms have the same filled value.
    a,b=w[tri("F6S")],w[tri("FSS")]
    def transform(x):
        return mul(sub(mul(lin(0,2),conj(x)),x),reciprocal(lin(-1,2)))
    for i in "12":
        x=w[tri(i+"F6")]
        assert x==w[tri(i+"S5")]
        assert mul(x,x)==add(transform(a),mul(x,transform(b)))
    assert w[tri("1F6")]!=w[tri("2F6")]
    K=cells(4,mu,L,trace)
    print("Verified inverse, metric and both cyclic eigenvectors.",len(W),len(K))
    return W,K


# Section 6. Simple summands and the based ring.
def path(vertices):
    result=[]
    for a,b in zip(vertices,vertices[1:]):
        e,=BETWEEN[int(a),int(b)]
        result.append(e)
    return tuple(result)


def check_paths(W,K):
    """Compose sources and sinks in characteristic zero."""
    @cache
    def coeff(loop,sink):
        table=W if len(loop)==3 else K
        a=EDGES[loop[0]][0]
        return mul(table[cyclic(loop)][sink],reciprocal(WEIGHTS[a]))

    def apply(source,moves):
        result={path(source):ONE}
        for pos,n in moves:
            out={}
            for x,c in result.items():
                if c==ZERO:
                    continue
                a=EDGES[x[pos]][0] if pos<len(x) else EDGES[x[-1]][1]
                if n>0:
                    for loop in paths(a,a,n):
                        y=x[:pos]+loop+x[pos:]
                        out[y]=add(out.get(y,ZERO),mul(c,coeff(loop,False)))
                else:
                    loop=x[pos:pos-n]
                    if EDGES[loop[-1]][1]!=a:
                        continue
                    y=x[:pos]+x[pos-n:]
                    out[y]=add(out.get(y,ZERO),mul(c,coeff(loop,True)))
            result=out
        return result

    # Offsets count strands to the left. A negative length deletes a loop.
    p2=((1,3),(3,-3))  # divide by delta below
    phi1=((0,3),(2,3),(4,-4))
    phi2=((1,3),(3,3),(5,-4))
    psi1=((4,4),(2,-3),(0,-3))
    psi2=((5,4),(3,-3),(1,-3))
    B3=((2,3),(4,-4))
    m=[]
    for moves,c in [(p2,lin(-1,1)),(phi2+psi1,ONE)]:
        out=apply("0346",moves)
        m.append([mul(c,out.get(path("035")+(e,),ZERO)) for e in BETWEEN[5,6]])
    assert m==[[lin(3,-2),ZERO],[elem(4,-13,9,0,0,0,0,0,0),elem(56,-126,56,0,0,0,0,10,1)]]
    g=[]
    for t in ("0351","0352","2540"):
        assert len(paths(int(t[0]),int(t[-1]),3))==1
        g.append(apply(t,phi1+psi2)[path(t)])
    z=elem(8,0,-5,0,0,0,1,0,0)
    assert g==[z,conj(z),z]
    for i in "12":
        u=apply("035"+i,phi1+p2+B3)[path("035"+i+i)]
        assert mul(u,lin(-1,1))[0]==Fraction(-511,64)
    print("Verified the two-dimensional minor, three character entries and both loops.")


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


# A split place for the Jacobian calculation in Section 7.
P, s, h, v = 71, 59, 36, 63
assert s*s%P == 2 and (h*h-4*s+5)%P == (v*v+7)%P == 0

def inv(x):
    return pow(x,-1,P)

def red(x):
    basis=(1,s,h,s*h,v,s*v,h*v,s*h*v)
    return sum(a*t.numerator*inv(t.denominator) for a,t in zip(basis,x))%P

weights=tuple(map(red,WEIGHTS))
assert all(weights) and (s+1)%P

def jacobian(W):
    """Ambient derivatives of all digons and one orientation of squares."""
    # The 18 unit coordinates fix all diagonal factors after the tree.
    fixed={BETWEEN[t][0] for t in TREE}
    for word in "034 346 356 555 55S 5FS 5F6 465 566 5SS 155 115 156 165 255 225 256 265".split():
        k=tri(word)
        assert W[k][0]==ONE
        e,=set(k)-fixed
        assert k.count(e)==(3 if word=="555" else 1)
        fixed.add(e)
    assert len(fixed)==24
    keys=sorted(W)
    vals=[red(W[k][dual]) for dual in (0,1) for k in keys]
    ids={k:i for i,k in enumerate(keys)}
    n=len(keys)
    assert n==43
    def var(e,t,g,dual=0):
        return ids[cyclic((e,t,g))]+n*dual

    piv={}
    count=0
    def check(terms,rhs):
        nonlocal count
        count+=1
        value=0
        row=[0]*(2*n)
        for c,mon in terms:
            b=c
            for j in mon:
                b=b*vals[j]%P
            value+=b
            # Differentiate each occurrence, including repeated indices.
            for i,j in enumerate(mon):
                b=c
                for x in mon[:i]+mon[i+1:]:
                    b=b*vals[x]%P
                row[j]+=b
        assert (value-rhs)%P==0
        for i in range(2*n):
            a=row[i]%P
            if not a:
                continue
            if i in piv:
                row=[(y-a*x)%P for x,y in zip(piv[i],row)]
            else:
                piv[i]=[inv(a)*x%P for x in row]
                break

    for (a,j),edges in BETWEEN.items():
        for e,f in product(edges,repeat=2):
            terms=((1,(var(e,t,g),var(f,t,g,1)))
                   for k in VERTICES for t,g in product(BETWEEN[j,k],BETWEEN[k,a]))
            check(terms,int(e==f)*(1+s)*weights[a]*weights[j])
    assert count==30
    for a,b in INDEX_PAIRS:
        left=[(j,e,f) for j in VERTICES for e,f in product(BETWEEN[a,j],BETWEEN[b,j])]
        for (j,e,f),(l,r,w) in product(left,repeat=2):
            terms=((inv(weights[k]),(var(e,t,g),var(f,t,h,1),var(r,u,g,1),var(w,u,h)))
                   for k in VERTICES
                   for g,h,t,u in product(BETWEEN[k,a],BETWEEN[k,b],BETWEEN[j,k],BETWEEN[l,k]))
            rhs=weights[a]*weights[j]*(weights[b]*int((e,f)==(r,w))
                                         +weights[l]*int(e==f and r==w))
            check(terms,rhs)
    assert count==584 and len(piv)==62
    print("Trivalent equations",count,"variables",2*n,"Jacobian rank at 71",len(piv))


def check_ring(N):
    """Character table and the based-ring identification in Section 1."""
    v=ZERO[:4]+(Fraction(1),)+ZERO[5:]
    w=scale(sub(v,ONE),Fraction(1,2))
    dims=tuple(lin(x[0],-x[1]) for x in WEIGHTS)
    chars=[
        WEIGHTS, dims,
        (ONE,ONE,ONE,ZERO,ZERO,ZERO,lin(-1)),
        (ONE,w,conj(w),ONE,ONE,ZERO,ZERO),
        (ONE,conj(w),w,ONE,ONE,ZERO,ZERO),
        (ONE,ZERO,ZERO,w,conj(w),lin(-1),ONE),
        (ONE,ZERO,ZERO,conj(w),w,lin(-1),ONE)
    ]
    codes=[lin(560,392),lin(560,-392),lin(4)]+[lin(7)]*4
    for i,row in enumerate(chars):
        for j,col in enumerate(chars):
            assert total(mul(x,conj(y)) for x,y in zip(row,col))==(codes[i] if i==j else ZERO)
        for j,k in INDEX_PAIRS:
            assert mul(row[j],row[k])==total(scale(x,c) for x,c in zip(row,N[j][k]))
    dual=(0,2,1,4,3,5,6)
    assert all(N[i][j][0]==int(j==dual[i]) for i,j in INDEX_PAIRS)
    maxima=[max(x for row in B for x in row) for B in N]
    assert maxima==[1,5,5,2,2,8,10]
    assert N[6][6]==[1,5,5,2,2,8,10]
    print("Characters and products agree. Maxima",maxima)


if __name__=='__main__':
    W,K=construct()
    check_paths(W,K)
    jacobian(W)
    check_ring(products())

