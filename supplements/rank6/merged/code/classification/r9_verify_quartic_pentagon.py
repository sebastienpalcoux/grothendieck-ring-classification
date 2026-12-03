"""Exact neutral-output and determinant tests in the half-E6 associator reduction."""
from itertools import product
import numpy as np

root = np.eye(16, dtype='int64')[1]
one = np.eye(16, dtype='int64')[0]
def mul(a,b):
    p=np.convolve(a,b)
    for j in range(30,15,-1):
        p[j-8]+=p[j]
        p[j-16]-=p[j]
    return p[:16]
power=[one]
for _ in range(47):
    power.append(mul(power[-1],root))
s3=power[4]+power[44]
hrw=np.array([
 [1,1,2,2,2,2,2,3,3,4],[1,1,-2,-2,-2,2,2,3,3,-4],
 [2,-2,0,0,0,5,-5,-2,2,0],[2,-2,0,-6,6,-2,2,-2,2,0],
 [2,-2,0,6,-6,-2,2,-2,2,0],[2,2,5,-2,-2,2,2,-2,-2,0],
 [2,2,-5,2,2,2,2,-2,-2,0],[3,3,-2,-2,-2,-2,-2,1,1,4],
 [3,3,2,2,2,-2,-2,1,1,-4],[4,-4,0,0,0,0,0,4,-4,0]])
code=np.array([0*one,one,one+s3,2*one+s3,3*one+s3,2*(one+s3),
               mul(power[12],3*one+s3)])
H=code[np.abs(hrw)]*np.sign(hrw)[:,:,None]
exp=np.array([0,24,36,20,20,8,32,0,24,0])
D=6*one+2*s3
D2=mul(D,D)
prime=786433
z=next(w for w in (pow(t,(prime-1)//48,prime) for t in range(2,prime))
       if pow(w,24,prime)!=1 and pow(w,16,prime)!=1)
u=np.array([pow(z,j,prime) for j in range(16)])
S=(H@u%prime)*pow(int(D@u%prime),-1,prime)%prime
dual=[0,1,2,4,3,5,6,7,8,9]
ir=np.array([pow(int(a),-1,prime) for a in S[0]])
N=((S[:,None,:]*S[None,:,:]%prime)@(S[dual]*ir%prime).T)%prime
assert N.max()<10
for i,j,k in product(range(10),repeat=3):
    assert np.array_equal(mul(H[i,k],H[j,k]),
        sum((N[i,j,h]*mul(H[0,k],H[h,k]) for h in range(10)),0*one))
P=(2,9)
nP=N[2]+N[9]
p2=nP[2]+nP[9]
assert list(p2)==[2,2,0,0,0,4,4,4,4,0]
assert list(p2@nP+2*(np.eye(10,dtype=int)[2]+np.eye(10,dtype=int)[9]))==[
    0,0,30,24,24,0,0,0,0,46]
rs={2:{0:[12],1:[0],5:[40],6:[28]},
    9:{0:[0],1:[36],5:[28],6:[16],7:[0,0],8:[12,36]}}
for i in P:
    for k,eigs in rs[i].items():
        assert len(eigs)==N[i,i,k]
        assert all((2*e-exp[k]+2*exp[i])%48==0 for e in eigs)
        tr=sum((N[a,b,i]*mul(mul(H[k,a],H[0,b]),
                    power[(2*exp[a]-2*exp[b]+exp[k]-exp[i])%48])
                for a,b in product(range(10),repeat=2)),0*one)
        assert np.array_equal(tr,mul(D2,sum((power[e] for e in eigs),0*one)))
ks=[0,1,5,6,7,8]
kspectra=[]
for k in ks:
    spec=[0] if k==0 else []
    for i in P:
        spec += [(e-rs[i][0][0])%48 for e in rs[i].get(k,[])]
    if N[2,9,k]:
        spec += [int(exp[k]//2),int(exp[k]//2+24)]*int(N[2,9,k])
    kspectra.append(sorted(spec))
assert kspectra==[[0,0,0],[36,36],[4,28,28,28],[16,16,16,40],
                   [0,0,0,24],[12,12,36,36]]
# Determinants below are exponents of a primitive 144th root.
dc=[(3*sum(rs[2].get(k,[]))+3*sum(rs[9].get(k,[]))+
     (72+3*(exp[k]-exp[2]-exp[9]))*N[2,9,k])%144 for k in ks]
possible=set()
for rx,rw in product(range(3),repeat=2):
    a={2:(-12+48*rx)%144,9:48*rw}
    dd=[sum(a[j]*N[i,j,k] for i in P for j in P)%144 for k in ks]
    dk=[(c+3*d)%144 for c,d in zip(dc,dd)]
    assert all(y%2==0 for y in dk)
    for signs in product([0,72],repeat=6):
        db=[(v//2+s-d)%144 for v,s,d in zip(dk,signs,dd)]
        tests=[(sum((b-c)*nP[k,j] for k,b,c in zip(ks,db,dc))
                +2*a.get(j,0)-72*(j in P))%144 for j in (2,3,4,9)]
        if not any(tests):
            possible.add((a[2],a[9]))
assert possible=={(84,0)}
print('Half-E6 central blocks, braid spectra, and unique determinant-compatible cubic phases verified.')
