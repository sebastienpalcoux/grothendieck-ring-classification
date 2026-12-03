"""Exact fixed-point resolution after stacking the quartic center with Ising.

Requires verify_ising_modular_data.py and its JSON. All identities are in
Z[zeta_48]. The signed two-strand traces are verified in Z[zeta_96].
"""
from itertools import combinations, permutations, product
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'classification'))
from verify_ising_modular_data import (E as old, F as fusion40, Ds, dC,
    exps as original_twists, mul, roots, one, s2, s3)
equal=np.array_equal
J=[20,21,28,29]
fermion=fusion40[6].argmax(axis=1)
assert J==[a for a in range(40) if fermion[a]==a]
even=[a for a in range(40) if equal(old[6,a],old[0,a])]
I=np.eye(4,dtype='int64')
nuli=I*0
spectra=[[-2*one,-2*one,one,one],[-2*one,-2*one,-2*one,2*one],
         [-2*mul(roots[12],s3),2*mul(roots[12],s3),0*one,0*one]]
for i,spec in zip([30,34,4],spectra):
    assert equal(old[i,J],[mul(q,old[0,a]) for a,q in zip(J,spec)])
A=[]
H=fusion40[30][np.ix_(J,J)]
ix=list(combinations(range(4),2))+[(a,a) for a in range(4)]
def allowed(m):
    return range(-m,m+1,2)
for v in product(*(allowed(H[a,b]) for a,b in ix)):
    m=I*0
    for (a,b),x in zip(ix,v):
        m[a,b]=m[b,a]=x
    if m.trace()==-2 and equal(m@m+m,2*I):
        A.append(m)
B=[]
for p in permutations(range(4)):
    for signs in product((-1,1),repeat=4):
        m=I[list(p)]*np.array(signs)
        if equal(m,m.T) and m.trace()==-2:
            B.append(2*m)
D=[]
for triple in combinations(combinations(range(4),2),3):
    for signs in product((-1,1),repeat=3):
        m=I*0
        for (a,b),v in zip(triple,signs):
            m[a,b]=v
            m[b,a]=-v
        # spectrum 0,0,+i sqrt(3),-i sqrt(3)
        if equal(m@m@m,-3*m):
            D.append(2*m)
solutions=[(a,b,d) for a,b,d in product(A,B,D) if
           equal(a@b,b@a) and equal((a-I)@(b+2*I),nuli) and
           equal(a@d,-2*d) and equal(b@d,-2*d)]
assert len(solutions)==8
assert all(equal(b,np.diag([-2,-2,-2,2])) for a,b,d in solutions)
a,b,d=solutions[0]
def flat(x): return tuple(x.ravel())
gauge=set()
for signs in product((-1,1),repeat=4):
    H=np.diag(signs)
    for orientation in (-1,1):
        gauge.add((flat(H@a@H),flat(H@b@H),flat(orientation*H@d@H)))
assert gauge=={(flat(a),flat(b),flat(d)) for a,b,d in solutions}

# 48 U, where U acts on the fixed-point difference subspace.
Z=np.zeros((4,4,16),dtype='int64')
omega=[[1,-1,0],[-1,1,0],[0,0,0]]
for a,b in product(range(3),repeat=2):
    Z[a,b]=16*mul(s3,roots[(36+16*omega[a][b])%48])
Z[3,3]=48*roots[12]
isnum=np.array([[one,one,s2],[one,one,-s2],[s2,-s2,one*0]])
labels=[(j,0,0) for j in even]+[(j,2,0) for j in range(40)
    if j not in even and j<fermion[j]]+[(j,2,h) for j in J for h in (-1,1)]
rank=len(labels)
assert rank==37
E=np.zeros((rank,rank,16),dtype='int64')
for i,(a,u,h) in enumerate(labels):
    for j,(b,v,k) in enumerate(labels):
        if h*k:
            E[i,j]=h*k*Z[J.index(a),J.index(b)]
        else:
            E[i,j]=(1 if h or k else 2)*mul(old[a,b],isnum[u,v])
exps=np.array([(original_twists[a]+3*int(u==2))%48 for a,u,_ in labels])
linear=(exps-1)%48
den=96
pol,ids=np.unique(E.reshape(-1,16),axis=0,return_inverse=True)
ids=ids.reshape((rank,rank))
pair=np.array([[mul(x,y)for y in pol]for x in pol])
rot=np.array([[[mul(z,w)for w in row]for row in pair]for z in roots])
twpol=np.array([[mul(z,x)for x in pol]for z in roots])
S2=pair[ids[:,:,None],ids[None,:,:]].sum(axis=1)
assert not S2[:,:,1:].any() and not (S2[:,:,0]%den**2).any()
C=S2[:,:,0]//den**2
assert C.min()==0 and C.max()==1 and np.all(C.sum(axis=0)==1)
dual=C.argmax(axis=1)
conj=pol@roots[-np.arange(16)]
assert equal(conj[ids],E[dual]) and equal(exps[dual],exps)
STS=rot[linear[None,:,None],ids[:,:,None],ids[None,:,:]].sum(axis=1)
assert equal(STS,den*twpol[(-linear[:,None]-linear)%48,ids])
for h in range(1,48,2):
    if h%3==0: continue
    image=(pol@roots[(h*np.arange(16))%48])[ids]
    signed={flat(s*row):i for i,row in enumerate(E) for s in (1,-1)}
    perm=[signed[flat(row)] for row in image]
    assert len(set(perm))==rank and not ((linear[perm]-h*h*linear)%48).any()
st3s=rot[(3*linear[None,:,None])%48,ids[:,:,None],ids[None,:,:]].sum(axis=1)
assert not st3s[((linear[:,None]-linear)%3)!=0].any()

# Propose structure constants at the split prime and certify them in Q(zeta).
prime=786433
u=next(t for t in (pow(i,(prime-1)//48,prime) for i in range(2,prime))
       if pow(t,24,prime)!=1 and pow(t,16,prime)!=1)
X=(E@np.array([pow(u,j,prime) for j in range(16)],dtype='int64')%prime)*pow(den,-1,prime)%prime
recip=np.array([pow(int(a),-1,prime) for a in X[0]])
Y=X[dual]*recip%prime
F=((X[:,None,:]*X[None,:,:]%prime)@Y.T)%prime
assert F.min()==0 and F.max()==35 and equal(F[:,:,0],C)
for j in range(rank):
    assert equal(pair[ids[:,j,None],ids[None,:,j]],F@pair[ids[:,j],ids[0,j]])
assert equal(F@twpol[-exps%48,ids[0]],twpol[(-exps[:,None]-exps)%48,ids])
F2=F.reshape(rank**2,rank)
allfour=(F2@F2[:,dual].T).reshape((rank,)*4)
powers=((F2*exps)@F2[:,dual].T).reshape((rank,)*4)
et=exps[:,None]+exps
assert not ((allfour*(et[:,:,None,None]+et[None,None,:,:])-powers
            -powers.transpose(0,2,1,3)-powers.transpose(0,2,3,1))%48).any()
for i,(a,u,h) in enumerate(labels):
    expect=mul(dC[a],s2 if u==2 else one)
    assert equal((2 if h else 1)*mul(Ds,E[0,i]),den*expect)
gauss=sum(mul(mul(x,x),roots[a]) for x,a in zip(E[0],exps))
assert equal(gauss,den*mul(E[0,0],roots[3]))

def self_braidings(e,N,spins,denominator):
    # With the paper's sign convention for S, conjugate the q-row in
    # Bantay's formula. Undo the half-twist using the even/odd basis of
    # Q(zeta_96) over Q(zeta_48).
    p,index=np.unique(e.reshape(-1,16),axis=0,return_inverse=True)
    r=len(spins)
    index=index.reshape(r,r)
    co=p@roots[-np.arange(16)]
    left=np.array([[mul(x,roots[-2*t%48]) for x,t in zip(row,spins)]
                   for row in co[index]])
    right=np.array([mul(x,roots[2*t%48]) for x,t in zip(e[0],spins)])
    D=np.einsum('abi,bz->aiz',N,right)
    # multiply over Z[zeta_48] retaining ordinary matrix multiplication on labels
    temp=np.zeros((r,r,31),dtype='int64')
    for j,k in product(range(16),repeat=2):
        temp[:,:,j+k]+=left[:,:,j]@D[:,:,k]
    for j in range(30,15,-1):
        temp[:,:,j-8]+=temp[:,:,j]
        temp[:,:,j-16]-=temp[:,:,j]
    temp=temp[:,:,:16].transpose(1,0,2)
    signs=np.zeros((r,r),dtype='int64')
    for q,t in enumerate(spins):
        v=np.array([mul(x,roots[-int(t//2)%48]) for x in temp[:,q]])
        if t%2:
            assert not v.any()
        else:
            assert not v[:,1:].any() and not (v[:,0]%denominator**2).any()
            signs[:,q]=v[:,0]//denominator**2
    diag=N[np.arange(r),np.arange(r)]
    assert np.all(diag>=abs(signs)) and not ((diag-signs)%2).any()
    return signs
traces=self_braidings(E,F,exps,den)
assert equal(abs(traces[:,0]),np.diag(C))
self_braidings(old,fusion40,original_twists,48)
print('rank 37, unique sign resolution, 50,653 integral Verlinde coefficients, maximum 35')
print('modular, congruence, balancing, Vafa, and all 2,969 self-braiding channels pass')
print('second indicators at rank 37:',{int(k):int(v) for k,v in zip(*np.unique(traces[:,0],return_counts=True))})
