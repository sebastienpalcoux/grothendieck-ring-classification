"""Force the absolute modular datum of any adjoint-E6 boundary at trace 576.

The necessary finite tests use the splitting prime 786433. The final
identification of the 20 known S rows uses exact cyclotomic identities.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
from math import isqrt
from verify_half_center import *

def ratios(bc,V,NP,h):
    P,w,q,oo=bc
    d=evaluate(hs[0],h)
    C=evaluate(hs,h)*inverses(d)%prime
    D0h=evaluate(Dhalf,h)
    bdim=evaluate(base_dims,h);Dabs=evaluate(Ds,h)
    Mat=np.column_stack([np.r_[hbranch[:,b],hbranch@(V if j==0 else NP.T-V)[:,b]] for b,j in product(range(10),range(2))])
    qh=(bdim@Mat%prime)*inv(Dabs)%prime
    rh=qh.reshape(10,2)*D0h%prime*inverses(d)[:,None]%prime
    Z=np.array(P)@C%prime
    wh=np.zeros((10,2),dtype=int)
    for b,zz in enumerate(Z):
        for j in range(2):
            wh[b,j]=divide(1-2*rh[b,j],rh[b,j]*zz) if zz else w[b,j]
    assert np.array_equal(wh*wh%prime,(1+Z[:,None]*wh)%prime)
    if h==1:assert np.array_equal(qh.reshape(10,2),q) and np.array_equal(wh,w)
    return (C.T[:,None,:]*(qh.reshape(10,2)*wh%prime)[:,:,None]%prime).reshape(20,10),qh
def handle(bc,V,NP,n0):
    P,w,q,oo=bc
    W=NP.T-V
    R=2*unit+V@W.T+W@V.T
    HS=(1,5,7,13,17,47)
    coeffs=[ratios(bc,V,NP,h) for h in HS]
    ms=[];Bs=[];mon=[]
    vrow=int(np.argwhere(q==inv(evaluate(Ds)))[0][1])
    frow=2+int(np.argwhere(q[1]==inv(evaluate(Ds)))[0][0])
    Ls=[]
    for m0 in product(*(range(1+isqrt(int(n0))) for n0 in R.diagonal())):
        m=np.array(m0,dtype='int64')
        if not m.any() or (np.outer(m,m)>R).any():continue
        e=hbranch@m;ny,ngy,nry=e; s=ny+ngy
        if nry-s and 2*s-nry:continue
        low=coeffs[0][0]@m%prime
        mo=divide(low[frow],low[vrow])
        if mo not in (1,prime-1): continue
        ms.append(m);Bs.append(tuple(low));mon.append(1 if mo==1 else -1)
    keys={x:i for i,x in enumerate(Bs)}
    assert len(keys)==len(ms)
    per=[]
    for idx,m in enumerate(ms):
        orb=[]
        for coef,qq in coeffs:
            row=coef@m%prime
            i=keys.get(tuple(row),-1)
            if i<0:
                i=keys.get(tuple(-row%prime),-1)
            orb.append(i)
        ap=NB[1]@m
        ff=tuple(coeffs[0][0]@ap%prime)
        orb.append(keys.get(ff,-1))
        per.append(orb)
    done=set();orbits=[]
    for i,m in enumerate(ms):
        if i in done:continue
        o={i};todo=[i]
        while todo:
            u0=todo.pop()
            if u0<0:continue
            new=set(per[u0])-o
            o.update(new);todo.extend(new)
        if -1 in o:continue
        done.update(o)
        mult=2 if any(per[k][-1]==k and mon[k]==1 for k in o) else 1
        mat=mult*sum(np.outer(ms[k],ms[k]) for k in o)
        if (mat>R).any():continue
        orbits.append((tuple(sorted(o)),mult,mat))
    acc=[]
    def rec(rem,ns):
        if rem.max()==0:
            acc.append(tuple(ns));return
        # Enumerate deterministically via pivot and exclusions.
        JJ=sorted((sum(bool(A[b,c]) and (A<=rem).all() for _,_,A in orbits),b,c)for b in range(10)for c in range(b,10)if rem[b,c]>0)
        _,b,c=JJ[0]
        poss=[k for k,(_,_,A) in enumerate(orbits) if A[b,c] and (A<=rem).all()]
        def split(j,R0):
            if R0[b,c]==0:
                rec(R0,ns);return
            if j==len(poss):return
            k=poss[j];A=orbits[k][2]
            while (R0>=0).all():
                split(j+1,R0)
                ns[k]+=1;R0=R0-A
            ns[k]=0
        split(0,rem)
    rec(R,[0]*len(orbits))
    assert len(acc)==len(set(acc))
    print('Frame',n0,'columns',len(ms),'orbits',len(orbits),'factorizations',len(acc),'ranks',Counter(20+sum(s*m*len(o)for (o,m,A),s in zip(orbits,ns)) for ns in acc),flush=True)
    return orbits,acc,ms,per,mon

def candidates(B,V,NP,chat=False):
 P,w,q,oo=B
 W=NP.T-V
 n0=np.array([np.r_[unit[b],M[:,b]] for b in range(10)for M in (V,W)]).T
 c=q.reshape(20,1)*np.c_[chi.T.repeat(2,axis=0), (w[:,:,None]*chi.T[:,None,:]%prime).reshape(20,10)]%prime
 a=np.array([np.kron(np.eye(2,dtype=int),m)for m in NB])
 t=np.block([[0*unit,unit],[unit,NP]])
 RR=np.array([*a,*[m@t for m in a]])
 prod=(n0.T @ RR.reshape(20,400)).reshape(20,20,20)@n0
 upper=np.einsum('ijk,jv->ivk',prod,n0[np.r_[dualh,dualh+10]])
 orbits,acc,ms,per,mon=handle(B,V,NP,0)
 ans=[]
 for ns in acc:
  cols=[np.r_[0*unit[0],ms[i]] for k,(o,h,A) in enumerate(orbits) for i in o for _ in range(h*ns[k])]
  N=np.c_[n0,np.array(cols).T]
  S=c@N%prime
  vr=np.argwhere(q[0]==inv(evaluate(Ds)))[0,0]
  assert all(S[vr])
  trip=((S[:,None,:]*S[None,:,:]%prime)@(S*inverses(S[vr])%prime).T)%prime
  if np.any(trip>upper): continue
  # f centralizer rank and fixed points
  frow=2+int(np.argwhere(q[1]==inv(evaluate(Ds)))[0,0])
  even=(S[vr]==S[frow])
  assert all(even | ((S[vr]+S[frow])%prime==0))
  ans.append((N,S,even,trip,ns))
 if chat:print('after Verlinde',[(N.shape[1],sum(even))for N,S,even,tr,ns in ans],flush=True)
 return ans

def twinfo(N,S,even):
 pure=N[10:,20:]
 ps,invp,ms=np.unique(pure.T,axis=0,return_inverse=True,return_counts=True)
 inds=np.array([np.flatnonzero(invp==i)[0]+20 for i in range(len(ps))])
 trunc=S[:,inds];L=S[:,:20];lo=hphase.repeat(2);phas=evaluate(roots)
 target=((phas[-lo%48,None]*(L*phas[None,-lo%48]%prime)%prime) - (L*phas[lo]%prime)@L.T)%prime
 us,vs=np.triu_indices(20)
 A=trunc[us]*trunc[vs]%prime;b=target[us,vs]
 aug=np.c_[A,b]
 piv=[];r=0
 for c in range(len(ps)+1):
  if (aug[r:,c]==0).all():continue
  j=r+np.flatnonzero(aug[r:,c])[0];aug[[j,r]]=aug[[r,j]]
  aug[r]=aug[r]*inv(aug[r,c])%prime
  for j in range(len(aug)):
   if j!=r:aug[j]=(aug[j]-aug[j,c]*aug[r])%prime
  piv.append(c);r+=1
 if len(ps) in piv:return []
 assert len(piv)>=len(ps)-3
 free=[i for i in range(len(ps)) if i not in piv]
 opts=[]
 for i,m in enumerate(ps):
  e=hbranch@m;ny,ngy,nry=e;s=ny+ngy
  orders=[9,15,33,39] if nry!=s else list(range(0,48,2))
  # If f fixes decoration and centralizes label, exponents come in opposite pairs.
  eo=np.array_equal(NB[1]@m,m)
  group=defaultdict(list)
  for seq in combinations_with_replacement(orders,int(ms[i])):
   if eo and even[inds[i]] and Counter(seq)!=Counter((e+24)%48 for e in seq): continue
   group[int(sum(phas[e] for e in seq)%prime)].append(seq)
  opts.append(group)
 print('tw groups',len(ps),'rank',len(piv),'free',free, 'lengths',[len(opts[j])for j in free],flush=True)
 sol=[]
 for vals in product(*(opts[j]for j in free)):
  v=(aug[:len(piv),-1]-aug[:len(piv),free]@np.array(vals,dtype=int))%prime
  if all(x in opts[i] for i,x in zip(piv,v)):
   nu=np.zeros(len(ps),dtype=int)
   nu[piv]=v;nu[free]=vals
   Ls=[opts[i][x]for i,x in enumerate(nu)]
   for seq in product(*Ls):
    pot={tuple(m):t for m,t in zip(ps,seq)}
    if not all(Counter(pot[tuple(NB[1]@m)])==Counter((e+(24 if even[inds[i]] else 0))%48 for e in pot[tuple(m)]) for i,m in enumerate(ps)):continue
    sol.append(seq)
 print('twists',len(sol),flush=True)
 return sol,ps,inds,invp

def restrict_norm(N,Z):
 return np.stack([hbranch@N[:10],hbranch@N[10:]]).reshape(6,-1)
def rotations(N,S,sol, iv,phaseb,order, RR,use_relative=False):
 # Return necessary allowed powers of the normalized trace modulo the splitting prime.
 rr=len(RR); zS=evaluate(roots); s0=S.shape[0]
 qr=order;D0m=evaluate(Dhalf)
 if use_relative:
  lowF=np.array([np.kron(np.eye(2,dtype=int),m).T@N[:,:20] for m in NB])
  pr=np.array([np.linalg.matrix_power(m,order)[0] for m in RR])
  dim=(lowF.transpose(2,0,1)@pr.T) # axes 20,10,20
  ro=N
  ph=(hphase.repeat(2)[:,None]-hphase)%48
  right=np.zeros((10,rr,rr),dtype='int64')
  for b in range(10):
   for c in range(10):
    val=Hd[dualh[b],c]*zS[(-order*hphase[c])%48]%prime
    right[b]=(right[b]+val*RR[c])%prime
 else:
  ro=restrict_norm(N,S)
  pr=np.array([np.linalg.matrix_power(m,order)[0] for m in RR])
  dim=ro[:,:20].T@pr.T
  ph=hphase.repeat(2)
 @lru_cache(None)
 def allowed(k,H,e):
  if e%k:return {0} if H%k==0 else set()
  if k==1:return {H*inv(zS[e])%prime}
  z=zS[48//k];adj=inv(zS[e//k])
  if k==2:return {(H-2*a)*adj%prime for a in range(H+1)}
  return {(H-a-b+a*z+b*(z*z%prime))*adj%prime for a in range(H+1)for b in range(H-a+1)}
 # Only check small multiplicities. Higher dimensions give weaker constraints.
 inds=[ix for ix in np.ndindex(*dim.shape) if dim[ix]<=30]
 al=[allowed(order,int(dim[ix]),int(ph[ix[:-1]])) for ix in inds]
 good=[]
 for seq in sol:
  phases=list(phaseb)
  for i in range(len(iv)):
   label=iv[i];phases.append(seq[label][sum(iv[:i]==label)])
  tv=(S*zS[(order*np.array(phases))%48])@ro.T%prime
  if use_relative:tv=np.einsum('ik,bkj->ibj',tv,right,optimize=True)%prime
  if all(tv[ix] in h for ix,h in zip(inds,al)):good.append(seq)
 return good

def match(N,S,ts):
 bs0=(Q@branch//2)[[0,1,4,2,5,3]]
 alt=restrict_norm(N,S)
 low=[tuple(a[:3])!=(0,0,0) for a in bs0.T]
 assert sum(low)==20
 for sig in (1,-1):
  sx=evaluate(E,sig)*inv(48)%prime; tx=sig*exps%48
  opts=[[k for k in range(40) if low[k]==(i<20) and ts[i]==tx[k] and np.array_equal(alt[:,i],bs0[:,k])]for i in range(40)]
  order=sorted(range(20),key=lambda i:len(opts[i]))
  def seek(a):
   if len(a)==20:
    v=[a[i]for i in range(20)];left=set(range(40))-set(v)
    for i in range(20,40):
     X=next((j for j in opts[i] if j in left and np.array_equal(S[:,i],sx[v[:20],j])),None)
     if X is None:return
     v.append(X);left.remove(X)
    return v
   i=order[len(a)]
   for j in opts[i]:
    if j in a.values() or S[i,i]!=sx[j,j] or any(S[i,i0]!=sx[j,j0]for i0,j0 in a.items()):continue
    a[i]=j;out=seek(a);del a[i]
    if out:return out
  res=seek({})
  if res:return sig,res

def modular_rank(matrix):
    a=matrix.copy()%prime
    rows=0
    for j in range(a.shape[1]):
        nonzero=np.flatnonzero(a[rows:,j])
        if not len(nonzero): continue
        i=rows+nonzero[0]
        a[[i,rows]]=a[[rows,i]]
        a[rows]=a[rows]*inv(a[rows,j])%prime
        a[rows+1:]=(a[rows+1:]-a[rows+1:,j,None]*a[rows])%prime
        rows+=1
    return rows

def exact_low(B,N,Sperm):
    P,w,q,oo=B
    numer=np.array(P)@hs
    full=restrict_norm(N,None)
    dim_i=full[:,:20].T@base_dims
    for i in range(20):
        b,k=divmod(i,2)
        db=hs[0,b]
        d0u=mul(Dhalf,dim_i[i])
        ddb=mul(Ds,db)
        if numer[b].any():
            wn=mul(db,ddb-2*d0u)
            wd=mul(d0u,numer[b])
        else:
            wn=one if w[b,k]==1 else -one
            assert w[b,k] in (1,prime-1)
            wd=one
        assert wd.any()
        for j in range(40):
            h0=N[:10,j]@hs[:,b]
            h1=N[10:,j]@hs[:,b]
            lhs=mul(Sperm[i,j],ddb)-48*mul(dim_i[i],h0)
            rhs=48*mul(dim_i[i],h1)
            # The denominators in the previous formula may exceed int64 after
            # polynomial multiplication. Use arbitrary precision for this comparison.
            def bigmul(a,b):
                raw=np.convolve(a.astype(object),b.astype(object))
                for k in range(30,15,-1):
                    raw[k-8]+=raw[k];raw[k-16]-=raw[k]
                return raw[:16]
            assert np.array_equal(bigmul(lhs,wd),bigmul(rhs,wn))

def closure(low):
    eye=np.eye(40,dtype='int64')
    pairs=[(4,5),(10,11),(12,13),(14,15),(18,19),(20,21)]
    U=np.array([eye[j]-eye[i] for i,j in pairs])
    source=np.vstack([48*eye[low,:,None]*one,conj[ids[low]],
              *[xi[t*exps%48,ids[low]] for t in range(48) if np.gcd(t,48)==1]])
    assert not np.einsum('ijf,kj->ikf',source,U).any()
    assert modular_rank(evaluate(source))==34
    SU=np.einsum('ij,jkc->ikc',U,E)
    assert np.array_equal(np.einsum('ijc,jk->ikc',SU,U.T@U),2*SU)
    SH=np.einsum('ijc,kj->ikc',SU,U)
    assert not (SH%2).any()
    T=exps[[i for i,j in pairs]]//3
    assert list(T)==[13,5,3,11,14,10]
    parts=[[0,1,5],[2,3,4]]
    for a in parts:
        assert not SH[np.ix_(a,[i for i in range(6) if i not in a])].any()
        # Simple T spectrum and the connected support graph of S imply irreducibility.
        edges=SH[np.ix_(a,a)].any(axis=2).astype(int)
        assert ((np.eye(3,dtype=int)+edges)@(np.eye(3,dtype=int)+edges)>0).all()
    assert all(dual[i]==j for i,j in pairs)
    # The modular second-indicator formula, evaluated as a vector using S
    # and pointwise multiplication. All intermediate vectors belong to H^perp.
    ds=X[0]
    phase=evaluate(roots)
    spectrum1=((ds*phase[(2*exps)%48]%prime)@X)%prime
    spectrum2=((ds*phase[(-2*exps)%48]%prime)@X)%prime
    weights=spectrum1*spectrum2%prime*inverses(ds)%prime
    nu=weights@X[dual].T%prime
    for v in (ds,phase[2*exps%48],spectrum1,spectrum2,weights,nu):
        assert not (U@v%prime).any()
    assert all(nu[i]==0 and nu[j]==0 for i,j in pairs)

def main():
    coeffs=coefficient_candidates(admissible_cols())
    B=coeffs[-1]
    NP,FF=frames(*B)
    assert len(FF)==4
    found=[]
    for V in FF:
        good=candidates(B,V,NP)
        assert sorted(N.shape[1] for N,*_ in good)==[34,37,37,40]
        for N,S,even,tr,ns in good:
            assert even.sum()==22
            trial=twinfo(N,S,even)
            if not trial or not trial[0]:continue
            assert N.shape[1]==40 and len(trial[0])==1296
            sols,ps,inds,iv=trial
            lo=hphase.repeat(2)
            ss=rotations(N,S,sols,iv,lo,2,Falt)
            assert len(ss)==1
            seq=ss[0]
            ts=np.r_[lo,[seq[j][sum(iv[:i]==j)] for i,j in enumerate(iv)]]
            sig,perm=match(N,S,ts)
            assert sig==1
            exact_low(B,N,E[np.ix_(perm[:20],perm)])
            closure(perm[:20])
            found.append(perm)
    assert len(found)==1
    print('Unique rank-40 branching and twist assignment. Exact equality of twenty rows; dimension 34 confirmed.')
    from verify_half_group16 import check
    check()

if __name__=='__main__':
    main()
