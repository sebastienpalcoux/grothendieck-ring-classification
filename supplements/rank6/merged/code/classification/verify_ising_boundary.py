"""The two boundary rings allowed by the six-label candidate Lagrangian object."""
from verify_ising_modular_data import *
from itertools import permutations

e=np.eye(6,dtype="int64")
rho=np.array([e[2]+e[5],e[2]-e[5],e[3]+e[4],e[3]-e[4]])
assert np.array_equal(branch.T@branch, np.einsum('k,kij->ij',lag,F))
a=branch[:,30]
b=branch[:,34]-a
assert np.array_equal(a,rho[2]) and np.array_equal(b,2*e[5])
assert np.array_equal(branch[:,4]-2*a-b,rho[0])
assert np.array_equal(branch[:,4]-2*a-2*b,rho[1])
assert np.array_equal(branch[:,16]-branch[:,0]-branch[:,6]-2*b-3*a,rho[3])
assert np.array_equal(branch[:,0],e[0]) and np.array_equal(branch[:,6],e[1])
assert np.all((branch[2]-branch[5])%2==0) and np.all((branch[3]-branch[4])%2==0)
def canonical(Y):
    return tuple(sorted(tuple(map(int,row))for row in Y))
Qs={}
count=0
for seq in permutations(range(4)):
    for sign in product([1,-1],repeat=4):
        # Q is twice an orthogonal identification on the two norm-2 root pairs.
        Q=2*e[:2].T@e[:2]+rho.T@(rho[list(seq)]*np.array(sign)[:,None])
        assert np.array_equal(Q@Q.T,4*e)
        Y=Q@branch
        if Y.min()<0 or (Y%2).any():continue
        fusion=np.einsum('ai,bj,ck,ijk->abc',Q,Q,Q,N6,optimize=True)
        if (fusion%8).any() or fusion.min()<0:continue
        Qs[canonical(Y//2)]=Q
        count+=1
assert count==16 and len(Qs)==2
Q=np.array([[2,0,0,0,0,0],[0,2,0,0,0,0],[0,0,-1,1,-1,1],
            [0,0,1,1,1,1],[0,0,-1,1,1,-1],[0,0,-1,-1,1,1]],dtype="int64")
assert set(Qs)=={canonical(branch),canonical(Q@branch//2)}
Falt=np.einsum('ai,bj,ck,ijk->abc',Q,Q,Q,N6,optimize=True)//8
order=[0,1,4,2,5,3]
Falt=Falt[np.ix_(order,order,order)]
base_alt=np.array([isi[0],isi[1],[[0,0,1],[0,0,1],[1,1,2]]])
N_alt=[np.kron(np.eye(2,dtype="int64"),m)for m in base_alt]
t_alt=np.block([[0*isi[0],isi[0]],[isi[0],base_alt[0]+base_alt[1]+2*base_alt[2]]])
assert np.array_equal(Falt,np.array(N_alt+[a@t_alt for a in N_alt]))
print("Two six-simple boundary tables, over Ising and Ad(E6), with maximum coefficients 8 and 16.")

# Hong--Rowell--Wang, section 2.1. We use S_0j weights multiplied by
# 6+2 sqrt(3). Each of X_1,...,X_5,U,V,W restricts with one copy of rho.
rho_branch=(Q@branch//2)[4]
rho_dim=one+s3
Dhalf=6*one+2*s3
ph=np.array([36,20,20,8,32,0,24,0])
de=[rho_dim]*5+[2*one+s3,2*one+s3,3*one+s3]
passing=[]
for sig in [1,-1]:
    if all(np.array_equal(mul(Dhalf,rho_branch@xi[(m*exps)%48,ids[0]]),
                          48*sum(mul(v,roots[(m*sig*e)%48])for e,v in zip(ph,de)))
           for m in range(48)):
        passing.append(sig)
print("All indicators of rho match the published half-E6 category for twist orientations",passing)
assert len(passing)==1

# All generalized one-step indicators on the half-E6 subcategory. The
# cyclotomic Fourier weights are checked individually for every twist, so
# the comparison holds for every integral degree, including negative ones.
# Published numerator types: 0,1,d=1+sqrt3,a=2+sqrt3,c=3+sqrt3,
# 2d and i*c. The two ambiguous X_2/X_3 give identical Fourier weights.
u0=0*one;r=one+s3;a=2*one+s3;c=3*one+s3
code=[u0,one,r,a,c,2*r,mul(roots[12],c)]
hrw=np.array([
[1,1,2,2,2,2,2,3,3,4],[1,1,-2,-2,-2,2,2,3,3,-4],
[2,-2,0,0,0,5,-5,-2,2,0],[2,-2,0,-6,6,-2,2,-2,2,0],
[2,-2,0,6,-6,-2,2,-2,2,0],[2,2,5,-2,-2,2,2,-2,-2,0],
[2,2,-5,2,2,2,2,-2,-2,0],[3,3,-2,-2,-2,-2,-2,1,1,4],
[3,3,2,2,2,-2,-2,1,1,-4],[4,-4,0,0,0,0,0,4,-4,0]],dtype=int)
hs=np.array([[np.sign(i)*code[abs(i)]for i in row] for row in hrw])
hphase=np.array([0,24,36,20,20,8,32,0,24,0])
hbranch=np.array([[1,0,0,0,0,0,0,1,0,1],
                  [0,1,0,0,0,0,0,0,1,1],[0,0,1,1,1,1,1,1,1,1]])
bigbranch=(Q@branch//2)[[0,1,4]]
weights=np.zeros((40,48,3,16),dtype="int64")
hweights=np.zeros((10,48,3,16),dtype="int64")
for phase in range(48):
    mask=exps==phase
    weights[:,phase]=np.einsum('ijc,yj->iyc',E[:,mask],bigbranch[:,mask])
    mask=hphase==phase
    hweights[:,phase]=np.einsum('ijc,yj->iyc',hs[:,mask],hbranch[:,mask])
    for row,y in product(range(40),range(3)):
        weights[row,phase,y]=mul(Dhalf,weights[row,phase,y])
hweights*=48
for j in range(40):
    if not bigbranch[:,j].any():
        assert not weights[j].any()
        continue
    opts=[a for a in range(10) if exps[j]==hphase[a] and
          np.array_equal(bigbranch[:,j],hbranch[:,a])]
    assert opts and all(np.array_equal(weights[j],hweights[a]) for a in opts)
print("All twist-resolved generalized indicators agree on the three half-E6 simples.")

# The alternate based ring cannot occur as a rank-6 modular or supermodular
# record. Its two characters with g=-1 have formal codegree four.
# Check the six equations d_j^2=D/4 after clearing the sqrt(2) in y.
alt2=[2*one,2*one,2*mul(r,r),mul(xd-one,xd-one),mul(xd-one,xd-one),
      mul(mul(r,r),mul(xd-one,xd-one))]
assert all(not np.array_equal(2*q,Ds) for q in alt2)
