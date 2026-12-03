from verify_ising_modular_data import *
from collections import Counter
N6 = [np.kron(np.eye(2,dtype="int64"),m) for m in isi]
t6 = np.block([[0*isi[0],isi[0]],[isi[0],3*(isi[0]+isi[1])+4*isi[2]]])
N6 = np.array(N6+[a@t6 for a in N6])
isE=np.array([[one,one,s2],[one,one,-s2],[s2,-s2,0*one]])
sa=np.array([[mul(isE[i,j],isE[k,l]) for j,l in product(range(3),repeat=2)]
             for i,k in product(range(3),repeat=2)])
tb=[0,24,9]
ta=np.array([(tb[i]-tb[j])%48 for i,j in product(range(3),repeat=2)])
relative_branch=np.einsum('bji,jz->zbi',base,n,optimize=True)
def alltr(order):
    rS=xi[(order*exps%48)[None,:],ids]
    v=np.einsum('zwc,yw->zyc',rS,n,optimize=True)
    ss=np.array([[mul(sa[b,c],roots[(-order*ta[c])%48])for c in range(9)]for b in range(9)])
    w=np.einsum('bcj,ckl->bklj',ss,base,optimize=True)
    # multiply coefficient tensors using the power reduction table
    raw=np.zeros((40,9,18,31),dtype="int64")
    for p,q in product(range(16),repeat=2):
        raw[:,:,:,p+q]+=np.einsum('zi,bij->zbj',v[:,:,p],w[:,:,:,q],optimize=True)
    for j in range(30,15,-1):
        raw[:,:,:,j-8]+=raw[:,:,:,j];raw[:,:,:,j-16]-=raw[:,:,:,j]
    return np.einsum('zwc,yw->zyc',rS,branch,optimize=True), raw[:,:,:,:16]
def check(tr, phase, branch, N, order, den):
    power=np.array([np.linalg.matrix_power(a,order)[0]for a in N])
    dims=branch@power.T
    bad=0;states=Counter()
    for ix in np.ndindex(*dims.shape):
        h=int(dims[ix]);e=int(phase[ix[:-1]])%48
        tr0=tr[ix]
        if e%order:
            states['outside']+=1
            if tr0.any() or h%order:bad+=1
            continue
        R=mul(tr0,roots[e//order])
        if (R%den).any():bad+=1;continue
        R=R//den
        if order==1:
            ok=np.array_equal(R,one*h)
        elif order==2:
            u=int(R[0]);ok=np.array_equal(R,one*u) and abs(u)<=h and (h+u)%2==0
        else:
            a,b=int(R[0]),int(R[8])
            unit8=roots[8]
            ok=np.array_equal(R,a*one+b*unit8)
            nums=[h+2*a+b,h-a+b,h-a-2*b]
            ok=ok and min(nums)>=0 and all(x%3==0 for x in nums)
        if not ok:bad+=1
        states['inside']+=1
    print('order',order,'rank',len(N), 'failures',bad,dict(states))
    assert bad==0
for order in [1,2,3]:
    a,b=alltr(order)
    check(a,exps,branch.T,N6,order,48)
    check(b,(exps[:,None]-ta)%48,relative_branch,N,order,192)
