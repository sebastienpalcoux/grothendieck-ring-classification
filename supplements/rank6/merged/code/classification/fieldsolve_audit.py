"""Independent forward-ellipsoid and Galois-norm replay for the sextic dimension cutoff."""
from math import isqrt,lcm
from fractions import Fraction as F
import fieldsolve_large as main
from sextic_odd import trace_basis
import sympy as sp
import numpy as np

def forward_points(metric,t,m,bound):
    U,d=trace_basis(t)
    assert m%d==0
    center=(m//d)*U[:,0]
    L=U[:,1:]
    Q=L.T*metric*L
    shift=-Q.inv()*L.T*metric*center
    B=F(bound-(center.T*metric*center)[0]+(shift.T*Q*shift)[0])
    forms=[]
    for i in range(len(shift)):
        inv=Q[i:,i:].inv()
        v=[sp.Integer(0)]*len(shift)
        for j in range(i):v[j]=(inv[0,:]*Q[i:,j])[0]
        v[i]=1
        offset=-sum(x*y for x,y in zip(v,shift))
        den=lcm(F(offset).denominator,*[F(y).denominator for y in v])
        forms.append(([int(y*den)for y in v[:i]],int(offset*den),den,F(1,inv[0,0])/den**2))
    pr=lcm(B.denominator,*[w.denominator for _,_,_,w in forms])
    x=[0]*len(shift)
    Ucols=L.tolist();cent=list(map(int,center))
    def walk(i,left):
        if i==len(shift):
            yield [k+sum(int(m)*v for m,v in zip(row,x))for k,row in zip(cent,Ucols)]
            return
        weights,offset,den,fac=forms[i]
        a=offset+sum(k*v for k,v in zip(weights,x))
        c=int(fac*pr);r=isqrt(left//c)
        for u in range(-((r+a)//den),(r-a)//den+1):
            x[i]=u;yield from walk(i+1,left-c*(u*den+a)**2)
    yield from walk(0,int(B*pr))

def galois_filter(a,b,q,B,H,target):
    one,g,mats,_,_=main.data(a,b)
    p=B@H.T%q
    G=[np.array((g**k).applyfunc(lambda x:x%q),dtype=np.int64) for k in (2,3,4)]
    tensor=np.asarray([m.tolist() for m in mats],dtype=np.int64)%q
    def multiply(x,y):
        return np.einsum('ni,ikj,nj->nk',x,tensor,y)%q
    a0=multiply(p,p@G[1].T%q)
    n=multiply(a0,multiply(a0@G[0].T%q,a0@G[2].T%q))
    return B[(n==np.array(one,dtype=np.int64)*target%q).all(axis=1)]

if __name__=='__main__':
    import concurrent.futures
    main.points=forward_points
    def audit(x):
        return main.solve(x,galois_filter)
    import sys
    cap=int(sys.argv[1]) if len(sys.argv)>1 else 10**8
    triples=main.candidates(cap)
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
        counts=list(pool.map(audit,triples))
    if cap==10**8:
        main.check_certificate(triples,counts)
    totals=tuple(map(sum,zip(*counts)))
    print('independent forward/Galois-norm check',len(triples),totals)
    if cap in (10**6,10**7,10**8):
        expected={10**6:(44,538798),10**7:(77,8273575),10**8:(131,81451541)}[cap]
        assert (len(triples),totals[0])==expected and totals[1:]==(12,0,0)
    else:
        assert totals[-1]==0
