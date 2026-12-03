"""Deterministic exact verification of the complete C5+40 Izumi tensor.

No floating-point arithmetic is used.  Rational coefficients are checked in
all 64 evaluations of the triangular radical algebra modulo split primes.
An explicit coefficient bound and CRT prove the characteristic-zero
identities.  Every index in Izumi (8.15)--(8.24) is covered; charge support
eliminates identically zero cubic entries before evaluating the others.

Run: python verify_exact_izumi_crt.py --tensor exact_izumi_tensor.json
"""
from pathlib import Path
from fractions import Fraction
from itertools import product
from math import isqrt,lcm,ceil
import argparse,hashlib,json,time
import numpy as np

HERE=Path(__file__).resolve().parent
F=Fraction
BAR=np.arange(8)^1
EPS=(-1)**np.arange(8)
CHARGE=np.array([(1,0),(2,0),(0,1),(0,2),(2,2),(1,1),(1,2),(2,1)],dtype=np.int64)
WEIGHTS=np.array([3**(j&1)*2**((j>>1)&1)*4**((j>>4)&1)for j in range(64)],dtype=np.int64)


def prime(n):
    if n<2:return False
    if n%2==0:return n==2
    return all(n%k for k in range(3,isqrt(n)+1,2))


def sqrt_mod(a,p):
    """One nonzero square root, or None.  Tonelli--Shanks, checked on exit."""
    a%=p
    if not a or pow(a,(p-1)//2,p)!=1:return None
    q=p-1;s=0
    while q%2==0:q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1:z+=1
    c=pow(z,q,p);x=pow(a,(q+1)//2,p);t=pow(a,q,p);m=s
    while t!=1:
        i=1;u=t*t%p
        while u!=1:u=u*u%p;i+=1
        if i>=m:return None
        b=pow(c,1<<(m-i-1),p)
        x=x*b%p;t=t*b*b%p;c=b*b%p;m=i
    assert x*x%p==a and x!=0
    return x


def evaluations(p):
    """All distinct 64 triangular evaluations, or None if p is not split."""
    rr=sqrt_mod(5,p);ss=sqrt_mod(3,p);ii=sqrt_mod(-1,p)
    if None in (rr,ss,ii):return None
    roots=[]
    for r in (rr,p-rr):
        hh=sqrt_mod((r-2)*pow(15,-1,p),p)
        tt=sqrt_mod(10+2*r,p)
        if hh is None or tt is None:return None
        for s,t in product((ss,p-ss),(tt,p-tt)):
            xx=sqrt_mod((-120+60*r+s*(3*r-5)*t)*pow(480,-1,p),p)
            if xx is None:return None
            for h,im,x in product((hh,p-hh),(ii,p-ii),(xx,p-xx)):
                roots.append((r,s,h,im,t,x))
    assert len(roots)==64 and len(set(roots))==64
    return roots


def basis_values(roots,p):
    out=[1]
    for value in roots:out.extend([v*value%p for v in out])
    assert len(out)==64
    return np.array(out,dtype=np.int64)


def modular_product(a,b,p):
    # Every operand is reduced first; the product is below 2^44.
    return np.remainder(np.asarray(a,dtype=np.int64)*np.asarray(b,dtype=np.int64),p)


def equal(a,b,p,label):
    e=np.remainder(np.asarray(a,dtype=np.int64)-np.asarray(b,dtype=np.int64),p)
    if np.any(e):
        key=tuple(map(int,np.unravel_index(np.flatnonzero(e)[0],e.shape)))
        raise AssertionError((label,p,key,int(e[key])))


def prepare(path):
    raw=path.read_bytes();data=json.loads(raw)
    values=[[F(a)for a in row]for row in data['values']]
    assert all(len(row)==64 for row in values)
    indices=np.array(data['indices'],dtype=np.int64)
    assert indices.shape==(5,8,8,8,8)
    assert all(0<=int(v)<len(values)for v in indices.ravel())
    D=lcm(*(v.denominator for row in values for v in row))
    nums=np.array([[int(v*D)for v in row]for row in values],dtype=np.int64)
    assert all(F(int(v),D)==a for row,arow in zip(nums,values)for v,a in zip(row,arow))
    iszero=np.all(nums==0,axis=1)
    r,s,t,u=np.indices((8,8,8,8))
    supported=np.all((CHARGE[r]+CHARGE[s]-CHARGE[t]-CHARGE[u])%3==0,axis=-1)
    assert np.count_nonzero(supported)==456
    assert np.all(iszero[indices[:,~supported]])
    assert np.array_equal(CHARGE[BAR],(-CHARGE)%3)
    # The weighted l1 norm is submultiplicative: each quadratic reduction
    # has weighted norm no greater than the square of its generator weight.
    reduction_norms=[F(5),F(3),F(1,3),F(1),F(16),F(103,120)]
    generator_weights=[3,2,1,1,4,1]
    assert all(a<=w*w for a,w in zip(reduction_norms,generator_weights))
    Nb=max(sum(abs(a)*int(w)for a,w in zip(row,WEIGHTS))for row in values)
    Nc=F(3,2);Nq=F(3);Ninv=F(47,5);Nrootinv=F(3,5);Nconst=F(21,5)
    # h^2 and x^2 can each occur at most once in a product of three basis
    # monomials. Their only denominators are15 and480. All other reductions
    # are integral. q^j has coefficient denominator dividing8, c has2.
    # 57600*D^3 therefore clears every equation8.15--8.24.
    T=57600*D**3
    bounds={
      '8.15':5*Nrootinv*Nq*Nb+Nc*Nq*Nb,
      '8.16-17':8*Nb+Ninv,
      '8.18-19':64*Nb**2+F(1,5)+Ninv,
      '8.21':Nb+Nq*Nb,
      '8.22':Nb+Nc**2*Nq*Nb,
      '8.23':Nb+Nc**2*Nb,
      # Charge conservation uniquely determines s,t from the internal q,
      # and uniquely determines the right-hand internal y.
      '8.24':40*Nc**2*Nb**3+Nq*Nb**2+Nc*Nconst,
    }
    H=ceil(T*max(bounds.values()))
    meta=dict(tensor_sha256=hashlib.sha256(raw).hexdigest(),denominator=D,
              values=len(values),nonzero_entries=int(np.count_nonzero(~iszero[indices])),
              weighted_b_norm=str(Nb),clearing_multiplier=T,coefficient_height_bound=H,
              equation_norm_bounds={k:str(v)for k,v in bounds.items()},
              support_quadruples=int(np.count_nonzero(supported)))
    return nums,indices,D,meta


def external_indices():
    allidx=np.indices((8,)*6).reshape(6,-1)
    r,u,v,w,pp,x=allidx
    keep=np.all((CHARGE[r]+CHARGE[v]+CHARGE[w]-CHARGE[u]-CHARGE[pp]-CHARGE[x])%3==0,axis=-1)
    ext=allidx[:,keep];r,u,v,w,pp,x=ext
    lookup=np.full((3,3),-1,dtype=np.int64)
    for j,(a,b)in enumerate(CHARGE):lookup[a,b]=j
    inner=[]
    for qq in range(8):
        sc=(CHARGE[v]+CHARGE[w]-CHARGE[qq])%3
        tc=(CHARGE[pp]+CHARGE[x]-CHARGE[qq])%3
        s=lookup[sc[:,0],sc[:,1]];t=lookup[tc[:,0],tc[:,1]]
        good=(s>=0)&(t>=0);where=np.flatnonzero(good)
        rr,uu,vv,ww,p0,xx=ext[:,where]
        assert np.all(((-CHARGE[rr]+CHARGE[uu])-(-CHARGE[t[where]]+CHARGE[s[where]]))%3==0)
        inner.append((where,s[where],t[where],rr,uu,vv,ww,p0,xx))
    yc=(CHARGE[v]+CHARGE[r]-CHARGE[pp])%3
    y=lookup[yc[:,0],yc[:,1]];ygood=np.flatnonzero(y>=0)
    # The second right-hand b then has the same support condition.
    assert np.all((CHARGE[x[ygood]]-CHARGE[w[ygood]]-CHARGE[y[ygood]]+CHARGE[u[ygood]])%3==0)
    constant=np.flatnonzero((r==u)&(w==BAR[v])&(x==BAR[pp]))
    return ext,inner,y,ygood,constant


EXT,INNER,Y,YGOOD,CONSTANT=external_indices()


def check_linear(bb,bc,roots,p):
    rr,ss,hh,im,tt,xx=map(int,roots)
    q=(rr-1+im*tt)*pow(4,-1,p)%p
    assert pow(q,5,p)==1 and q!=1
    qp=np.array([pow(q,j,p)for j in range(5)],dtype=np.int64)
    xi=(1+im*ss)*pow(2,-1,p)%p
    assert pow(xi,3,p)==p-1
    cs=np.array([xi]*4+[pow(xi,-1,p)]*4,dtype=np.int64)
    csbar=np.array([pow(int(v),-1,p)for v in cs],dtype=np.int64)
    invd=(-20+9*rr)*pow(5,-1,p)%p
    invroot=rr*pow(5,-1,p)%p
    r,s,t,u=np.indices((8,8,8,8))
    for g in range(5):
        phases=np.array([pow(q,g*h,p)for h in range(5)],dtype=np.int64)
        lhs=modular_product((phases@bb.reshape(5,-1))%p,invroot,p).reshape((8,)*4)
        rhs=modular_product(bb[g,s,BAR[t],BAR[r],u],cs[u],p)
        rhs=modular_product(rhs,pow(q,2*g*g,p),p)
        rhs=(-EPS[r]*EPS[t]*rhs)%p
        equal(lhs,rhs,p,('8.15',g))
        rhs=modular_product(bb[-g%5,t,BAR[s],r,BAR[u]],pow(q,2*g*g,p),p)
        equal(bc[g],EPS[s]*EPS[u]*rhs,p,('8.21',g))
        rhs=modular_product(bb[-g%5,BAR[r],u,BAR[t],s],cs[r],p)
        rhs=modular_product(rhs,csbar[t],p)
        rhs=modular_product(rhs,pow(q,2*g*g,p),p)
        equal(bc[g],EPS[r]*EPS[t]*rhs,p,('8.22',g))
        rhs=modular_product(bb[g,BAR[t],BAR[u],BAR[r],BAR[s]],cs[t],p)
        rhs=modular_product(rhs,csbar[r],p)
        equal(bb[g],EPS[r]*EPS[s]*EPS[t]*EPS[u]*rhs,p,('8.23',g))
    equal(np.einsum('rsru->su',bb[0]),-invd*np.eye(8,dtype=np.int64),p,'8.16')
    equal(np.einsum('rsts->rt',bb[0]),-invd*np.eye(8,dtype=np.int64),p,'8.17')
    M=bb.transpose(0,1,3,2,4).reshape(5,64,64)
    Mc=bc.transpose(0,1,3,2,4).reshape(5,64,64)
    target=np.tile(np.eye(64,dtype=np.int64)*pow(5,-1,p),(5,1,1))
    cap=np.eye(8,dtype=np.int64).ravel();target[0]-=invd*np.outer(cap,cap)
    # At most64 reduced products:64*(2^22-1)^2<2^50<2^63.
    equal(Mc.transpose(0,2,1)@M,target,p,'8.18')
    equal(M@Mc.transpose(0,2,1),target,p,'8.19')
    return q,cs,csbar


def check_cubic(bb,bc,roots,p,q,cs,csbar):
    r,u,v,w,pp,x=EXT
    nn=EXT.shape[1]
    AA=[];BB=[];CC=[]
    for qq,(where,s,t,rr,uu,vv,ww,p0,xx)in enumerate(INNER):
        aa=bc[:,vv,ww,qq,s]
        b0=bb[:,BAR[rr],uu,BAR[t],s]
        factor=modular_product(cs[rr],csbar[t],p)*EPS[rr]*EPS[t]%p
        b0=modular_product(b0,factor[None,:],p)
        cc=bb[:,p0,xx,qq,t]
        AA.append(aa);BB.append(b0);CC.append(cc)
    invconst=(9-4*int(roots[0]))*pow(5,-1,p)%p
    constant=np.zeros(nn,dtype=np.int64)
    ids=CONSTANT
    constant[ids]=modular_product(cs[u[ids]],invconst,p)*EPS[BAR[pp[ids]]]*EPS[v[ids]]%p
    yr,yy,yp=YGOOD,Y[YGOOD],pp[YGOOD]
    for h,k in product(range(5),repeat=2):
        lhs=np.zeros(nn,dtype=np.int64)
        for qq,(where,*_)in enumerate(INNER):
            acc=np.zeros(len(where),dtype=np.int64)
            for g in range(5):
                z=modular_product(AA[qq][g],BB[qq][(g+h)%5],p)
                acc+=modular_product(z,CC[qq][(g+k)%5],p)
            lhs[where]+=acc
        rhs=np.zeros(nn,dtype=np.int64)
        z=modular_product(bb[k,yp,yy,v[yr],r[yr]],bb[h,x[yr],BAR[w[yr]],yy,BAR[u[yr]]],p)
        z=modular_product(z,pow(q,(-h*k)%5,p),p)
        rhs[yr]=EPS[u[yr]]*EPS[w[yr]]*z
        equal(lhs-rhs+constant,0,p,('8.24',h,k))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--tensor',type=Path,default=HERE/'exact_izumi_tensor.json')
    ap.add_argument('--output',type=Path,default=Path(__file__).with_suffix('.json'))
    ap.add_argument('--max-primes',type=int,default=100)
    args=ap.parse_args();start=time.time()
    nums,indices,D,meta=prepare(args.tensor)
    meta.update(external_cubic_indices=int(EXT.shape[1]),
                total_cubic_entries_per_evaluation=25*8**6,
                evaluated_cubic_entries_per_evaluation=25*int(EXT.shape[1]),
                arithmetic='Exact signed64-bit integer operations, with reduction before each product.',
                primes=[],crt_product=1,passed=False)
    print('Exact tensor',json.dumps({k:v for k,v in meta.items()if k not in ['equation_norm_bounds','primes']}),flush=True)
    p=(2**22-1)-((2**22-2)%60)
    while meta['crt_product']<=2*meta['coefficient_height_bound']:
        if len(meta['primes'])>=args.max_primes:break
        while True:
            if p<3_900_000:raise RuntimeError('Unexpected shortage of split primes in the configured interval.')
            roots=evaluations(p)if prime(p)and D%p else None
            if roots is not None:break
            p-=60
        assert p<2**22 and p>max(480,D) and len(roots)==64
        C=nums%p;invD=pow(D,-1,p)
        for number,root in enumerate(roots):
            vals=basis_values(root,p)
            vc=vals.copy();vc[[j for j in range(64)if j&8]]*=-1;vc%=p
            values=modular_product((C@vals)%p,invD,p)
            conjugates=modular_product((C@vc)%p,invD,p)
            bb=values[indices];bc=conjugates[indices]
            q,c,cb=check_linear(bb,bc,root,p)
            check_cubic(bb,bc,root,p,q,c,cb)
            if (number+1)%8==0:print('prime',p,'evaluations',number+1,'/64','seconds',round(time.time()-start,2),flush=True)
        meta['primes'].append(dict(prime=p,evaluations=[list(map(int,r))for r in roots],all_equations_passed=True))
        meta['crt_product']*=p;meta['elapsed_seconds']=time.time()-start
        args.output.write_text(json.dumps(meta,indent=2)+'\n')
        print('Completed prime',p,'CRT product',meta['crt_product'],'required >',2*meta['coefficient_height_bound'],flush=True)
        p-=60
    meta['passed']=meta['crt_product']>2*meta['coefficient_height_bound']
    meta['elapsed_seconds']=time.time()-start
    meta['conclusion']=('Every equation8.15--8.24 vanishes exactly in the specified radical algebra.'
                        if meta['passed']else 'Incomplete CRT bound; no exact conclusion yet.')
    args.output.write_text(json.dumps(meta,indent=2)+'\n')
    print(meta['conclusion'],flush=True)
    if not meta['passed']:raise SystemExit(1)


if __name__=='__main__':main()
