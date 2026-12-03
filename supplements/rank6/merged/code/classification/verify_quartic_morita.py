"""All Lagrangian objects and based Morita duals of the two quartic candidates."""
import hashlib
import json
from itertools import product
import numpy as np
import sympy as sp
from verify_ising_modular_data import (
    E, F, dC, den, exps, ids, lag, mul, one, roots, xi,
)

twist_one = np.flatnonzero(exps == 0).tolist()
assert twist_one == [0, 1, 8, 9, 16, 17]
equations = np.transpose(E[:,twist_one], (0,2,1)).copy()
for j, label in enumerate(twist_one):
    equations[label, 0, j] -= den
system = sp.Matrix(equations.reshape(-1, 6))
basis = sp.Matrix([[1,1,1,1,2,0],[1,1,1,1,0,2]]).T
assert system.rank() == 4 and system*basis == sp.zeros(640,2)
assert np.array_equal(F[6,6], np.eye(40, dtype=int)[0])

# Three length-two vectors, oriented to have positive dimension.
pivots = [0,6,30,18,4]
comb = np.array([[1,0,0,0,0], [0,1,0,0,0], [0,0,1,0,0],
                 [0,0,-1,-1,1], [0,0,0,2,-1]])
twice_dimensions = np.array([2*one, dC[30], dC[4]-dC[18]-dC[30], 2*dC[18]-dC[4]])
assert sp.Matrix(twice_dimensions.T).rank() == 4
fold = np.zeros((4,4,4), dtype=int)
for i,j in product(range(4),repeat=2):
    answer = sp.Matrix(twice_dimensions.T).gauss_jordan_solve(
        sp.Matrix(mul(twice_dimensions[i],twice_dimensions[j]))/2)[0]
    assert all(coef.is_Integer for coef in answer)
    fold[i,j] = [int(coef) for coef in answer]
assert list(fold[1,1]) == [1,6,4,4] and list(fold[1,2]) == [0,4,4,3]
assert list(fold[1,3]) == [0,4,3,2] and list(fold[2,2]) == [1,4,2,2]
assert list(fold[2,3]) == [0,3,2,2] and list(fold[3,3]) == [1,2,2,2]

# Pauli matrices over the rationals give the signed products in the negative corner.
a = np.diag([1,-1])
b = np.array([[0,1],[1,0]])
matrices = np.array([np.eye(2, dtype=int),a,a@b,b])
signed = np.array([[[int(np.sum(m*(u@v))//2) for m in matrices] for v in matrices] for u in matrices])
assert np.all(signed % 2 == fold % 2)
ring = np.zeros((8,8,8), dtype=int)
for i,j in product(range(8),repeat=2):
    f = fold[i//2,j//2]
    s = signed[i//2,j//2]*(-1)**((i+j)%2)
    ring[i,j,::2] = (f+s)//2
    ring[i,j,1::2] = (f-s)//2
assert ring.min()==0 and ring.max()==3 and np.array_equal(ring[0], np.eye(8,dtype=int))
for i,j in product(range(8),repeat=2):
    assert np.array_equal(ring[i]@ring[j], np.einsum('k,kij->ij',ring[j,i],ring))

# Public tensor SHA-256 from the Atlas metadata for R8_3_941.
atlas_order = [0,4,5,1,6,7,3,2]
atlas_tensor = ring[np.ix_(atlas_order, atlas_order, atlas_order)].tolist()
encoded = json.dumps(atlas_tensor, separators=(',', ':')).encode()
assert hashlib.sha256(encoded).hexdigest() == '8ae4007492dee167ab8b3f4f16310ee368482da03696e20ed7cceea34bec64e6'

for label in [16,17]:
    obj=lag.copy()
    obj[label]=2
    obj[33-label]=0
    gram = np.einsum('i,ijk->jk',obj,F)
    assert np.array_equal(comb@gram[np.ix_(pivots,pivots)]@comb.T, np.diag([1,1,2,2,2]))
    rows=comb@gram[pivots]
    assert not (rows[2:]%2).any()
    rows[2:]//=2
    assert rows.min()==0
    branch8=rows[[0,1,2,2,3,3,4,4]]
    assert np.array_equal(branch8.T@branch8, gram)
    assert np.array_equal(np.einsum('ijk,ic,jd->cdk',ring,branch8,branch8), F@branch8.T)
    # The first and third nonunit orbits consist of self-duals; the middle pair is dual.
    indicators=branch8@xi[2*exps%48,ids[0]]
    assert np.array_equal(indicators, 48*np.outer([1,1,1,1,0,0,1,1],one))
print('Three torus-invariant objects. The two rank-eight cases give one noncommutative based ring of multiplicity three.')
