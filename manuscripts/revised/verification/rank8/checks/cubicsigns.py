"""Signed multiplication and second indicators for two cubic based rings."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from cubic import Cubic
from cubichigh import moment
from cubicsmall import ellipsoid, dot, sub, columns, gramlists, complete, tensor

K = Cubic(7)
Z = (1,4,4)


def squares(x):
    return K.tr(K.mul(x,x))


def cubic(x):
    return (1,-K.tr(x),(K.tr(x)**2-squares(x))//2,-K.norm(x))


def times(a,b):
    result = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            result[i+j] += x*y
    return tuple(result)


def polynomials(real,bound):
    # Characteristic polynomials with two cubic orbits.
    basis = (K.one,K.r,K.U)
    H = tuple(K.tr(K.mul(v,w)) for j,v in enumerate(basis) for w in basis[j:])
    residues = (0,0,0) if real else (1,0,0)
    triples = []
    for x in ellipsoid(H,bound):
        if tuple(y%2 for y in x)!=residues:
            continue
        if x==min(x,K.sigma(x),K.sigma(K.sigma(x))):
            triples.append(x)
    result = defaultdict(list)
    for e,h in product(triples,repeat=2):
        if not any(e):
            continue
        m = bound-squares(e)-squares(h)
        if m<0:
            continue
        g = times(cubic(e),cubic(h))
        for a in range(-isqrt(2*m),isqrt(2*m)+1):
            if a%2:
                continue
            for c in range(0,m+1,2):
                if a*a>2*c:
                    continue
                b = (a*a-c)//2
                if b%2 or (not real and (a*a!=4*b or a%4)):
                    continue
                result[times(g,(1,-a,b))].append((e,h,a,b))
    return result


def adjugates(A):
    # Coefficients of det(TI-A) and adj(TI-A), in descending order.
    n = len(A)
    I = range(n)
    B = [[int(i==j) for j in I] for i in I]
    r = [1]
    matrices = []
    for k in range(1,n+1):
        matrices.append(B)
        # In this recursion the factors commute and are symmetric.
        B = [[dot(a,b) for a in A] for b in B]
        t = -sum(B[i][i] for i in I)
        assert t%k==0
        r.append(t//k)
        for i in I:
            B[i][i] += t//k
    assert all(not any(b) for b in B)
    return tuple(r),matrices


def fixed_tree(A,tree,vertices):
    T = [r[:] for r in A]
    P = [(i,j) for i in vertices for j in vertices
         if i<=j and A[i][j] and (i,j) not in tree]
    for z in product(*(range(-A[i][j],A[i][j]+1,2) for i,j in P)):
        for (i,j),x in zip(P,z):
            T[i][j] = T[j][i] = x
        yield T


def real_matrices(A):
    tree = [(0,7),(2,7),(4,7),(2,5),(2,6),(3,4),(7,7)]
    I = (0,2,3,4,5,6,7)
    vectors = [v for v in product((-2,0,2),repeat=4)
               if next((a for a in v if a),0)>=0]
    for T in fixed_tree(A,tree,I):
        f,B = adjugates([[T[i][j] for j in I] for i in I])
        coeff = [tuple(b[i][j]*(1+(i!=j))
                       for i in range(1,5) for j in range(i,5)) for b in B]
        for v in vectors:
            for j,x in enumerate(v,2):
                T[1][j] = T[j][1] = x
            w = tuple(v[i]*v[j] for i in range(4) for j in range(i,4))
            # Coefficients after bordering the principal minor at index 1.
            u = [f[1]]+[t-dot(w,b) for t,b in zip(f[2:]+(0,),coeff)]
            for d in (-2,0,2):
                T[1][1] = d
                yield T,(1,)+tuple(s-d*t for s,t in zip(u,f))


def pair_matrices(A):
    tree = [(0,7),(3,7),(1,3),(2,3),(3,4),(1,5),(1,6),(7,7)]
    for T in fixed_tree(A,tree,range(8)):
        yield T,adjugates(T)[0]


def signed(real,A):
    bound = sum(dot(v,v) for v in A)
    S = polynomials(real,bound)
    n = 0
    exceptions = []
    for T,f in (real_matrices if real else pair_matrices)(A):
        n += 1
        if f in S:
            assert f==adjugates(T)[0]
            for e,h,a,b in S[f]:
                assert e[1:]!=(0,0) and h==(0,0,0)
                if T==A:
                    assert cubic(e)==(1,-6,-16,-8)
                    exceptions.append("ordinary")
                else:
                    assert not any(T[1][j] for j in range(8) if j!=1)
                    exceptions.append("isolated")
    print("  signed:",bound,len(S),n,sorted(exceptions))


def P(v):
    return (3*squares(v)-K.tr(v)**2)//2


def indicators(real,data):
    d,G,U,V = data
    F = (4,8,8,8,28) if real else (7,7,8,8,8)
    s = Q(19,56)
    M = s*s+sum(Q(3,f*f) for f in F)
    # The direct Frobenius at two is sigma squared.
    assert all(t%2==0 for t in sub(K.sigma(K.r1),K.U))
    count = [0,0,0,0]
    for signs in product((1,-1),repeat=7 if real else 5):
        v = (1,)+signs if real else (1,)+signs[:4]+(0,0,signs[4])
        b = tuple(Q(dot(v,x)) for x in G)
        b = (Q(dot(v,U)),)+b+(Q(dot(v,V)),) if real else (Q(dot(v,U),2),)*2+b
        if b[0]!=int(not real):
            continue
        count[0] += 1
        Y = K.mul(Z,tuple(dot(v,t) for t in zip(*d)))
        if P(Y)>448:
            continue
        count[1] += 1
        t = Q(K.tr(Y),56)
        assert t==1-sum(x/f for x,f in zip(b,F))
        if not moment(F,b,s,t,M):
            continue
        count[2] += 1
        w = K.sigma(K.sigma(Y))
        a = P(tuple(2*x+y for x,y in zip(Z,w)))
        h = 4*P(sub(Z,w))
        r = 9*448-a-h
        if r<0 or r*r<4*a*h:
            continue
        count[3] += 1
        assert min(v)>=0
        assert Y==((2,0,0) if real else (0,0,8))
        assert b==((0,2,2,2,4) if real else (1,1,0,0,0))
    print("  indicators:",*count)


def run():
    for kind,data in sorted(complete(gramlists(*columns(K,Z,56))),reverse=True):
        print("Cubic sign tests",kind)
        from inventory import validate, generated
        A = tensor(kind,data)
        r = validate(A)
        assert all(len(generated(A,r["dual"],j))==8 for j in range(1,8))
        signed(kind=="real",A[7])
        indicators(kind=="real",data)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
