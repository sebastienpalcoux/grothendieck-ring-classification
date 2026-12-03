"""Exact odd defect dimensions and the compulsory equivariantized ring."""
from itertools import product
import numpy as np
from verify_ising_modular_data import Ds,E,F,branch,dC,dual,exps,ids,mul,one,s2,xd

fermion=F[6].argmax(axis=1)
assert np.array_equal(branch[:,16],[1,1,0,4,2,4])
assert np.array_equal(branch[:,17],[1,1,0,2,4,4])
assert fermion[16]==17 and np.array_equal(E[6,16],-E[0,16])
assert [i for i in range(40) if np.array_equal(dC[i],one)] == [0,6]
assert not any(np.array_equal(dC[i],2*one) for i in range(40))

def candidates(k):
    hits=[]
    for i in range(40):
        for mult in (1,2):
            # Twice the odd defect lift dimension.
            q=mult*(2 if fermion[i]!=i else 1)*mul(s2,dC[i])
            test=16*mul(Ds,Ds)-(64+8*k*k)*mul(Ds,q)+(64+8*k*k)*mul(q,q)
            if not test.any():
                hits.append((i,mult))
    return hits

assert all(not candidates(k) for k in (2,4,6,8))
small=candidates(0)
assert small==[(i,1) for i in [4,5,10,11,12,13,14,15]]
orbits={tuple(sorted({i,int(fermion[i])})) for i,m in small}
assert orbits=={(4,11),(5,10),(12,13),(14,15)}
assert {tuple(sorted(dual[list(a)])) for a in orbits if
        tuple(sorted(dual[list(a)]))!=a}=={(4,11),(5,10)}

# Order of simples: 1,p,a,pa,s,ps,t,pt,Y.
e=np.eye(9,dtype=int)
table=np.zeros((9,9,9),dtype=int)
def translate(g,i):
    if i<4:return i^g
    if i==8:return i
    return i ^ ((g&1) ^ int(g>=2 and i in (6,7)))
for i,j in product(range(4),range(9)):
    table[i,j]=table[j,i]=e[translate(i,j)]
basic={
 (4,4):e[0]+e[2], (4,6):e[8], (4,8):e[6]+e[7],
 (6,6):e[1]+e[2]+6*e[8]+4*(e[6]+e[7]),
 (6,8):e[4]+e[5]+6*(e[6]+e[7])+8*e[8],
 (8,8):e[:4].sum(axis=0)+12*e[8]+8*(e[6]+e[7]),
}
for i,j in product(range(4,9),repeat=2):
    a,b=sorted((i-(i%2),j-(j%2)))
    sign=(i+j)%2
    table[i,j]=basic[a,b][[translate(sign,u) for u in range(9)]]
assert np.array_equal(table,table.transpose(1,0,2))
assert table.max()==12
assert table[:,:,0].argmax(axis=1).tolist()==[0,1,2,3,4,5,7,6,8]
for i,j in product(range(9),repeat=2):
    assert np.array_equal(table[i]@table[j],np.einsum('k,kmn->mn',table[j,i],table))
dims=np.array([one]*4+[s2]*2+[mul(s2,xd)]*2+[2*xd])
assert np.array_equal(sum(mul(v,v) for v in dims),2*Ds)
for i in range(9):
    assert np.array_equal(table[i]@dims,np.array([mul(dims[i],v) for v in dims]))
print('Four allowed dimension-D/4 defects and their duality; the rank-nine ring has multiplicity twelve.')
