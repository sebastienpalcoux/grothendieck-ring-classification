"""Exact replay of the conductor-48 rank-40 candidate center of R6_8_1660.

Run with Python 3 and NumPy, with ising_center_40.json alongside this script.
All characteristic-zero identities are checked in Z[z]/(z^16-z^8+1).
"""
import json
from itertools import product
from pathlib import Path
import numpy as np

data = json.loads(Path(__file__).with_name("ising_center_40.json").read_text())
den = data["denominator"]
pol = np.array(data["polynomials"], dtype="int64")
ids = np.array(data["S"], dtype="int64")
exps = np.array(data["T"], dtype="int64")
n = np.array(data["restriction"], dtype="int64").T
rank = len(exps)
assert rank == 40 and den == 48 and n.shape == (18, rank)
assert np.array_equal(ids, ids.T)
assert np.gcd.reduce(np.r_[48, exps]) == 1

def reduce(coeff):
    coeff = np.array(coeff, dtype="int64")
    for j in range(len(coeff)-1, 15, -1):
        coeff[j-8] += coeff[j]
        coeff[j-16] -= coeff[j]
    return coeff[:16]

def mul(x,y):
    return reduce(np.convolve(x,y))

one = np.eye(16,dtype="int64")[0]
root = np.eye(16,dtype="int64")[1]
roots = [one]
for _ in range(47):
    roots.append(mul(roots[-1],root))
roots = np.array(roots)
assert np.array_equal(mul(roots[-1],root),one)
pair = np.array([[mul(x,y) for y in pol] for x in pol])
conj = np.array([sum(c*roots[-j] for j,c in enumerate(x)) for x in pol])
E = pol[ids]  # 48 S
EtE = pair[ids[:,:,None],ids[None,:,:]].sum(axis=1)
assert np.array_equal(EtE[:,:,1:], np.zeros_like(EtE[:,:,1:]))
assert not (EtE[:,:,0] % den**2).any()
C = EtE[:,:,0] // den**2
assert C.min()==0 and C.max()==1 and np.all(C.sum(axis=0)==1)
dual = C.argmax(axis=0)
assert np.array_equal(E[dual], conj[ids])
assert np.array_equal(exps[dual],exps)

rot = np.array([[[mul(w,roots[q]) for w in row] for row in pair] for q in range(48)])
STS = rot[exps[None,:,None],ids[:,:,None],ids[None,:,:]].sum(axis=1)
xi = np.array([[mul(w,t) for w in pol] for t in roots])
rhs = den*xi[(-exps[:,None]-exps)%48,ids]
assert np.array_equal(STS,rhs)

# Galois signed permutations and the coprime-factor commutator give the
# Coste--Gannon congruence test at 48=16*3 (Theorem 2(b)).
signed_rows = {tuple((sign*row).flat):i
               for i,row in enumerate(E) for sign in (-1,1)}
for h in range(1,48):
    if np.gcd(h,48)!=1:
        continue
    image = pol@roots[(h*np.arange(16))%48]
    perm = np.array([signed_rows[tuple(row.flat)] for row in image[ids]])
    assert len(set(perm))==rank and np.all((exps[perm]-h*h*exps)%48==0)
st3s = rot[(3*exps[None,:,None])%48,ids[:,:,None],ids[None,:,:]].sum(axis=1)
assert not st3s[((exps[:,None]-exps)%3)!=0].any()

# Split-prime evaluation proposes integral fusion rules. The following
# characteristic-zero diagonalization proves every proposed coefficient.
prime = 786433
u = next(t for t in (pow(i,(prime-1)//48,prime)for i in range(2,prime))
         if pow(t,24,prime)!=1 and pow(t,16,prime)!=1)
X = (E@np.array([pow(u,j,prime)for j in range(16)],dtype="int64") %prime)
X = X*pow(den,-1,prime)%prime
recip = np.array([pow(int(a),-1,prime) for a in X[0]])
Y = X[dual]*recip%prime
F = ((X[:,None,:]*X[None,:,:]%prime)@Y.T)%prime
assert F.min()==0 and F.max()==18
for j in range(rank):
    left = pair[ids[:,j,None], ids[None,:,j]]
    right = F@pair[ids[:,j],ids[0,j]]
    assert np.array_equal(left,right)
assert np.array_equal(F[0],np.eye(rank,dtype=int))
assert np.array_equal(F[:,:,0],C)

# Balancing, relative to the S convention in which STS=T^-1 S T^-1.
ds = xi[-exps%48,ids[0]]
unrot = F@ds
assert np.array_equal(unrot,xi[(-exps[:,None]-exps)%48,ids])

# Vafa determinant identities for every four incoming labels, in exponent form.
F2 = F.reshape(rank**2,rank)
allfour = (F2 @ F2[:,dual].T).reshape((rank,)*4)
powers = ((F2*exps) @ F2[:,dual].T).reshape((rank,)*4)
et = exps[:,None]+exps
assert not ((allfour*(et[:,:,None,None]+et[None,None,:,:])-powers
             -powers.transpose(0,2,1,3)-powers.transpose(0,2,3,1))%48).any()

# Both the positive vacuum row and the forgetful dimension identities
# are fixed algebraically using FPdim(t)=3+2 sqrt(2)+2 sqrt(3)+sqrt(6).
s2=roots[6]+roots[-6]
s3=roots[4]+roots[-4]
xd = 3*one+2*s2+2*s3+mul(s2,s3)
Ds = 4*(one+mul(xd,xd))
dI = [one,one,s2]
dA = [mul(a,b) for a,b in product(dI,repeat=2)]
dR = np.array(dA+[mul(xd,a) for a in dA])
dC = n.T@dR
assert np.array_equal(np.array([mul(Ds,q)for q in E[0]]),den*dC)
assert np.array_equal(sum(mul(q,q)for q in dC),mul(Ds,Ds))
gauss = sum(mul(mul(q,q),roots[e]) for q,e in zip(dC,exps))
assert np.array_equal(gauss,Ds)

# Check the full based-ring map to the relative center, including every
# mixed and exterior product. The six-simple ring is obtained on forgetting.
isi = np.array([np.eye(3,dtype="int64"), [[0,1,0],[1,0,0],[0,0,1]],
                [[0,0,1],[0,0,1],[1,1,0]]])
M = np.array([np.kron(a,b) for a,b in product(isi,repeat=2)])
P=3*M[8]+2*M[6]+2*M[7]
eye=np.eye(9,dtype="int64")
tm=np.block([[0*eye,eye],[M[4],P]])
base=[np.kron(np.eye(2,dtype="int64"),a) for a in M]
N=np.array(base+[a@tm for a in base])
assert np.array_equal(F@n.T,np.einsum('aib,aj,ik->jkb',N,n,n,optimize=True))
assert np.array_equal(n[:,dual],np.vstack([n[:9],M[4]@n[9:]]))
positive_fermion = np.flatnonzero(np.all(E[6]==E[0],axis=1))
assert len(positive_fermion)==22
assert np.all(F[6].sum(axis=0)==1) and np.trace(F[6])==4
assert exps[6]==24

# The candidate algebra over the vacuum has six summands and defines
# a rank-one modular invariant. Its dimension is that of a Lagrangian algebra.
forget = np.zeros((3,9),dtype="int64")
for y,z in product(range(3),repeat=2):
    forget[:,3*y+z] = isi[y,z]
branch = np.kron(np.eye(2,dtype="int64"),forget)@n
lag = branch[0]
assert lag.sum()==6 and np.array_equal(np.flatnonzero(lag),[0,1,8,9,16,17])
base6 = [np.kron(np.eye(2,dtype="int64"),m) for m in isi]
tm6 = np.block([[0*isi[0],isi[0]],[isi[0],3*(isi[0]+isi[1])+4*isi[2]]])
N6 = np.array(base6+[a@tm6 for a in base6])
assert np.array_equal(F@branch.T,np.einsum('aib,aj,ik->jkb',N6,branch,branch,optimize=True))
assert np.all(branch.sum(axis=1)>0)
assert np.all(exps[lag>0]==0)
assert np.array_equal(E.transpose(0,2,1)@lag,den*lag[:,None]*one)
assert np.array_equal(lag@dC,Ds)

# Check second Frobenius--Schur indicators of the full modular datum.
prodvac=pair[ids[0,:,None],ids[0,None,:]]
weighted=np.array([[mul(prodvac[a,b],roots[(2*(exps[a]-exps[b]))%48])
                    for b in range(rank)] for a in range(rank)])
fs=F.reshape(rank**2,rank).T@weighted.reshape(rank**2,16)
assert np.array_equal(fs[:,1:],np.zeros_like(fs[:,1:]))
assert not (fs[:,0]%den**2).any()
fs=fs[:,0]//den**2
assert np.array_equal(np.abs(fs),np.diag(C))
print(f"rank {rank}, twist order 48, {len(pol)} distinct normalized S entries")
print(f"{rank**3} fusion coefficients in [0,{F.max()}], all exact")
print("positive dimensions, central charge 1, level 48, balancing, Vafa, and modular relations verified")
print("rank-22 fermion centralizer, four fixed simples, full restriction, vacuum invariant verified")
print("second indicators", {i:int(np.sum(fs==i)) for i in [-1,0,1]})
