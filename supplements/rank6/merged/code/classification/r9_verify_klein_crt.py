"""Prove the Klein associators' pentagons and unitarity at completely split primes."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import ceil, isqrt, prod
from pathlib import Path
import gzip
import json
import sys
import numpy as np
from sympy import isprime, sqrt_mod
from r9_klein_radical_field import F, ONE, TWO, Q, sc

def read(path):
    with (gzip.open(path,'rt') if str(path).endswith('.gz') else open(path)) as f:
        return json.load(f)

def load_tables(block_path, edge_path):
    data=read(block_path)
    rad=[sc(v[:4],Q(1,v[4])) for v in data['radicands']]
    assert len(data['coefficients'])==281 and all(144%v[4]==0 for v in data['radicands'])
    classes=[F.root(a) for a in rad]
    # cos(pi/8), sin(pi/8), inverse sqrt(2), with the specified positive square roots.
    trig=[F.root(x) for x in [(Q(1,2),Q(1,4),0,0),(Q(1,2),Q(-1,4),0,0)]]
    edges={}
    maxterms=0
    for name,rows in read(edge_path).items():
        _,block,n=name.split('_')
        j=int(name[1]);n=int(n)
        rr,cc,hh,ll=np.array(rows,dtype=np.int64).T
        assert 0<=int(min(cc))<=int(max(cc))<=281
        maxterms=max(maxterms,max(Counter(rr).values()))
        edges.setdefault(block,{})[j]=(n,rr,cc,hh,ll)
    assert all(len(v)==5 for v in edges.values()) and len(edges)==6
    # 12 times each coordinate is an algebraic integer. At every embedding
    # the root is a sixteenth root of absolute value 1, and 2 clears each
    # 1/sqrt(2)^l for l=0,1,2. Thus 24 times each edge entry is integral.
    maxrad=ceil(max(sum(abs(x)*c for x,c in zip(a,(1,2,2,3))) for a in rad))
    cap=max(1,2*(1+isqrt(maxrad)))*maxterms
    height=2*(24*68*cap)**3
    return data['coefficients'],classes,trig,edges,height

def in_base(a,base,p):
    val=0
    for x,y in zip(a,base):
        t=Fraction(x)
        if t.denominator%p==0:raise ZeroDivisionError
        val+=t.numerator*pow(t.denominator,-1,p)*int(y)
    return val%p

def embeddings(p):
    x,y=(sqrt_mod(k,p) for k in (2,3))
    if x is None or y is None:return []
    ii=sqrt_mod(-1,p)
    if not ii:return []
    out=[]
    for u,v in product((int(x),-int(x)),(int(y),-int(y))):
        base=(1,u,v,u*v%p)
        vals=[sqrt_mod(in_base(t,base,p),p) for t in F.gens]
        if any(v is None or not v for v in vals):return []
        for signs in product((1,-1),repeat=len(vals)):
            radical=[1]
            for s,t in zip(signs,vals):radical += [(s*int(t)*w)%p for w in radical]
            out.append((base,radical,int(ii)))
    return out

def test(p,embeddings,coefficients,classes,trig,edges):
    for base,radical,ii in embeddings:
        def ev(c):
            mask,a=c
            return in_base(a,base,p)*radical[mask]%p
        vals=np.array(list(map(ev,classes)),dtype=np.int64)
        codes=np.array(coefficients,dtype=np.int64)
        comps=np.sign(codes)*vals[abs(codes)]%p
        c,s=map(ev,trig)
        for i in (ii,-ii):
            z=(c+i*s)%p
            root=np.array([pow(z,h,p) for h in range(16)],dtype=np.int64)
            assert root[8]==p-1
            invsqrt2=(root[2]+root[-2])*pow(2,-1,p)%p
            lengths=np.array([1,invsqrt2,invsqrt2**2%p],dtype=np.int64)
            x=(comps[:,0]+i*comps[:,1])%p
            star=(comps[:,0]-i*comps[:,1])%p
            cut=0
            for n in (2,2,8,9,8,8):
                b=x[cut:cut+n*n].reshape(n,n);a=star[cut:cut+n*n].reshape(n,n)
                assert not ((b@a.T-np.eye(n,dtype=np.int64))%p).any()
                cut+=n*n
            assert cut==len(x)
            x=np.r_[1,x]
            for block,sector in edges.items():
                mats=[]
                for j in range(5):
                    n,r,k,h,l=sector[j]
                    vec=np.zeros(n*n,dtype=np.int64)
                    np.add.at(vec,r,(x[k]*root[h]%p)*lengths[l]%p)
                    mats.append((vec%p).reshape(n,n))
                a,b,c0,d,e=mats
                assert not ((c0@(b@a%p)-e@d)%p).any(),(p,block)
    assert 68*p*p<2**63

def main():
    here=Path(__file__).resolve().parent
    cert=load_tables(here/'r9_klein_radical_candidate.json',
                     sys.argv[1] if len(sys.argv)>1 else here/'r9_klein_edges.json.gz')
    assert len(F.gens)==2
    product_p=1
    print('Radical generators:',F.gens,'conjugate bound:',cert[-1],flush=True)
    # All embeddings are taken at each split prime. A cleared residual
    # alpha then has norm divisible by p^[K:Q], including both choices of i.
    for p in range(1000033,1000000+100000,16):
        if not isprime(p):continue
        maps=embeddings(p)
        if not maps:continue
        test(p,maps,*cert[:-1])
        product_p*=p
        print('Verified',p,'at',2*len(maps),'embeddings, product',product_p,flush=True)
        if product_p>cert[-1]:break
    assert product_p>cert[-1]
    print('All six Klein pentagon blocks and all six unitarity identities hold in characteristic zero.')

if __name__=='__main__':
    main()
