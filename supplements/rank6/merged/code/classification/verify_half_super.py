"""Even branching lattice, its congruences, and the rank-22 condensation test."""
from verify_ising_boundary import *
even=np.flatnonzero(X[0]==X[6])
assert len(even)==22
Ar=np.array([int(i in (0,1,8,9)) for i in range(40)])
assert np.array_equal(branch[:,even].T@branch[:,even], np.einsum('k,kij->ij',Ar,F)[np.ix_(even,even)])
# Twice the even dimension is the total dimension of a Lagrangian.
assert np.array_equal(2*Ar@dC,Ds)
w=branch[:,30];b=branch[:,4]-branch[:,30]-branch[:,34];c=b+branch[:,30]-branch[:,34]
root_basis=np.array([branch[:,0],branch[:,6],w,b,c])
assert np.array_equal(root_basis@root_basis.T, np.diag([1,1,2,2,2]))
flat=root_basis@branch[:,even];factors=np.array([1,1,2,2,2])[:,None]
assert (flat%factors==0).all() and np.array_equal(root_basis.T@(flat//factors),branch[:,even])
assert not ((b-c)%2).any()
w2,b2,c2=(Q@np.array([w,b,c]).T//2).T
assert not ((w2-b2)%2).any()
assert np.array_equal((w2-b2)//2,np.eye(6,dtype=int)[4])
# Pair (w,c) would create a simple dimension different from every
# dimension in both rank-six rings. Here w+c has positive dimension.
dims1=np.array([one,one,s2,xd,xd,mul(s2,xd)])
y=2*one+s2+s3+mul(s2,s3)
dims2=np.array([one,one,one+s3,y,y,mul(one+s3,y)])
doubled=(w+c)@dims1
assert not any(np.array_equal(doubled,sign*2*d) for d in list(dims1)+list(dims2) for sign in (-1,1))
print('Rank-22 even condensation Gram matrix, five integral lattice generators, and distinct rank-six splitting tests verified.')
