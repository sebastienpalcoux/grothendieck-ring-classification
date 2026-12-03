"""Check the three-strand sectors of the putative R'(4) center in Q(zeta_24)."""
import json
from itertools import product
from pathlib import Path

from sympy import QQ
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.ddm import DDM

here = Path(__file__).resolve().parent
data_file = next(p for p in (here/'klein_rank26_reconstruction.json',
    here.parent/'classification/klein_rank26_reconstruction.json') if p.is_file())
data = json.loads(data_file.read_text())
K = QQ.cyclotomic_field(24)
z = K.unit
zero, one = K.zero, K.one
tw = [12,0,0,12,21,0,12,21,4,16,8,20,5,5,13,13,6,6,18,18,9,9,12,0,18,0]
N = data['fusion_rules']
S = [[sum((QQ(v)*z**i for i,v in enumerate(reversed(c))),zero) for c in row]
     for row in data['normalized_S']]
d = [s/S[1][1] for s in S[1]]
Y = [9,10,16,19]
phase = [8,16,3,21]
for j,p in zip(Y,phase):
    h = sum((S[j][a]*S[1][b]*N[a][b][2]*z**((2*(tw[a]-tw[b])+tw[j])%24)
             for a,b in product(range(26),repeat=2) if N[a][b][2]),zero)
    assert h == z**p
assert [k for k,n in enumerate(N[2][2]) if n] == Y
assert all(N[2][2][k] == 1 for k in Y)

def mat(rows):
    n = len(rows)
    return DomainMatrix.from_rep(DDM([[K.convert(v) for v in row] for row in rows],(n,n),K))

def trace(M):
    return sum((M[i,i].element for i in range(M.shape[0])),zero)

def tw_matrices(e,sign):
    lam = [z**i for i in e]
    if len(e) == 1:
        return mat([lam]), mat([lam])
    if len(e) == 2:
        a,b = lam
        return mat([[a,a],[0,b]]), mat([[b,0],[-b,a]])
    if len(e) == 3:
        a,b,c = lam
        h = a*c/b+b
        return mat([[a,h,b],[0,b,b],[0,0,c]]),mat([[c,0,0],[-b,b,0],[b,-h,a]])
    a,b,c,d = lam
    # det=1, hence b*c is a square root of b*c/(a*d).
    h = sign*b*c
    u = one+one/h+one/h**2
    return (mat([[a,u*b,u*c,d],[0,b,(one+one/h)*c,d],[0,0,c,d],[0,0,0,d]]),
            mat([[d,0,0,0],[-c,c,0,0],[h*b,-(h+1)*b,b,0],
                 [-h**3*a,(h**3+h**2+h)*a,-(h**2+h+1)*a,a]]))

def certificate(e,full):
    n = len(e)
    I = mat([[int(i==j) for j in range(n)] for i in range(n)])
    for sign in ((1,-1) if n==4 else (1,)):
        A,B = tw_matrices(e,sign)
        assert A*B*A == B*A*B
        if (A*B)**3 == I*z**full:
            break
    else:
        raise AssertionError((e,full))
    def spectral_projector(T,i):
        P = I
        for j in e:
            if i != j:
                P = P*(T-I*z**j)*(one/(z**i-z**j))
        return P
    pa = {i:spectral_projector(A,i) for i in e}
    pb = {i:spectral_projector(B,i) for i in e}
    return A,B,{(i,j):trace(pa[i]*pb[j]) for i,j in product(e,repeat=2)}

# Each tuple describes the spectrum of one simple subquotient.
spectra = {3:[(8,16)],5:[(8,),(16,)],6:[(3,21)],9:[(8,3,21)],
           10:[(16,3,21)],16:[(21,)],17:[(8,16,3)],18:[(8,16,21)],
           19:[(3,)],22:[tuple(phase)],23:[tuple(phase)]}
assert set(spectra) == {j for j in range(26) if any(N[2][k][j] for k in Y)}
total = {(i,j):zero for i,j in product(phase,repeat=2)}
sector = {}
for y,parts in spectra.items():
    assert sorted(i for part in parts for i in part) == sorted(
        i for k,i in zip(Y,phase) for _ in range(N[2][k][y]))
    for e in parts:
        A,B,P = certificate(e,tw[y])
        for ij,v in P.items(): total[ij] += d[y]*v
        sector[y] = A,B,P
for a,b in product(range(4),repeat=2):
    assert total[phase[a],phase[b]] == d[Y[a]]*d[Y[b]]/d[2]
assert sector[22][2][8,3] != 0  # the alternative two-block decomposition gives zero

sqrt2 = z**3+z**21
sqrt3 = z**2+z**22
assert sector[22][2][8,3] == -6+QQ(9,2)*sqrt2+5*sqrt3-QQ(7,2)*sqrt2*sqrt3
for y in (9,17):
    A,B,_ = sector[y]
    if y==9:
        assert trace(A*B.inv()) == 2-sqrt2
    else:
        w = trace(A**3*B.inv())
        conjugate = sum((QQ(v)*z**((5*i)%24) for i,v in enumerate(reversed(w.to_list()))),zero)
        cc = sum((QQ(v)*z**((-i)%24) for i,v in enumerate(reversed(conjugate.to_list()))),zero)
        assert conjugate*cc == 6+4*sqrt2
print('All cubic sectors and the sixteen partial-trace identities hold exactly.')
print('Both three-dimensional braid representations have an infinite-order word.')
