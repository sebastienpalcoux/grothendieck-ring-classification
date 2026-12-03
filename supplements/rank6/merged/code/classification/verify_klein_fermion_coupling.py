"""A finite-field rank certificate bounding fermion couplings at R'(4)."""
from itertools import combinations, combinations_with_replacement
from sympy import GF
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.ddm import DDM

# 5 is a primitive root modulo 97. The map zeta_24 -> 5^4
# reduces the cyclotomic model, with no denominators vanishing.
F = GF(97)
z = F(5)**4
one,zero = F.one,F.zero
assert z**24 == one and z**12 != one and z**8 != one

def mat(a):
    m,n = len(a),len(a[0])
    return DomainMatrix.from_rep(DDM([[F.convert(v) for v in row] for row in a],(m,n),F))

def braid(full):
    a,b,c,d = [z**i for i in (8,16,3,21)]
    for sign in (1,-1):
        h = sign*b*c
        u = one+one/h+one/h**2
        A = mat([[a,u*b,u*c,d],[0,b,(one+one/h)*c,d],[0,0,c,d],[0,0,0,d]])
        B = mat([[d,0,0,0],[-c,c,0,0],[h*b,-(h+1)*b,b,0],
                 [-h**3*a,(h**3+h**2+h)*a,-(h**2+h+1)*a,a]])
        I = mat([[int(i==j) for j in range(4)] for i in range(4)])
        if (A*B)**3 != I*F(full):
            continue
        # Unique upper unitriangular eigenvector matrix for this triangular A.
        W = [[F(int(i==j)) for j in range(4)] for i in range(4)]
        for j in range(4):
            for i in range(j-1,-1,-1):
                s = sum((A[i,k].element*W[k][j] for k in range(i+1,j+1)),zero)
                W[i][j] = s/(A[j,j].element-A[i,i].element)
        W = mat(W)
        return W.inv()*B*W
    raise AssertionError('missing central character')

P,M = braid(1),braid(-1)
Pi,Mi = P.inv(),M.inv()
# Variable 0 is every diagonal of U, with 12 further free variables.
indices = {(i,i):0 for i in range(4)}
for k,ij in enumerate(((i,j) for i in range(4) for j in range(4) if i!=j),1):
    indices[ij] = k
variables = range(13)
pairs = list(combinations_with_replacement(variables,2))
positions = {p:i for i,p in enumerate(pairs)}
rows = []
for i in range(4):
    for j in range(4):
        linear = [zero]*13
        for k in range(4):
            linear[indices[i,k]] += M[i,k].element*Pi[k,j].element
            linear[indices[k,j]] += P[i,k].element*Mi[k,j].element
        for a in variables:
            q = [zero]*len(pairs)
            for b,v in enumerate(linear):
                q[positions[tuple(sorted((a,b)))]] += v
            rows.append(q)
for i,k in combinations(range(4),2):
    for j,l in combinations(range(4),2):
        q = [zero]*len(pairs)
        q[positions[tuple(sorted((indices[i,j],indices[k,l])))]] += one
        q[positions[tuple(sorted((indices[i,l],indices[k,j])))]] -= one
        rows.append(q)
rank = mat(rows).rank()
assert len(pairs)==91 and rank==89
print('Quadratic constraints on fermion couplings have rank at least 89 out of 91.')

# Direct witnesses for both surviving ratios D_22/D_11 in the cyclotomic field.
from verify_klein_cubic_braids import K, z, zero, one, phase, certificate, mat
from itertools import product

def canonical_braid(full):
    A,B,_ = certificate(phase,full)
    W = [[K.convert(int(i==j)) for j in range(4)] for i in range(4)]
    for j in range(4):
        for i in range(j-1,-1,-1):
            t = sum((A[i,k].element*W[k][j] for k in range(i+1,j+1)),zero)
            W[i][j] = t/(A[j,j].element-A[i,i].element)
    W = mat(W)
    return W.inv()*B*W

P,M = canonical_braid(0),canonical_braid(12)
Pi,Mi = P.inv(), M.inv()
witnesses = [
    (z**6,[-1,1,0,-1,3,-1],[1,3,1,0,-1,-1,0]),
    (-z**6,[2,-1,0,1,-3,1,0,0],[2,0,0,1,1,1,0,-1]),
]
for ratio,cy,ch in witnesses:
    evaluate = lambda seq: sum((K.convert(k)*z**i for i,k in enumerate(reversed(seq))),zero)/K.convert(3)
    diag = [one, ratio, evaluate(cy),evaluate(ch)]
    G = mat([[diag[j]*M[i,j].element/diag[i] for j in range(4)] for i in range(4)])
    assert (G*Pi)**2 == mat([[-int(i==j) for j in range(4)] for i in range(4)])
print('Both projective coupling matrices pass exactly in Q(zeta_24).')
