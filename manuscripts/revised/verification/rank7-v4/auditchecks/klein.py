"""Stress check in §16.5. Uses neither of the two special Klein-group
obstructions for the third four. For six records we use a different
relative tensor product, and verify all global and local quotients.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from multi_rows import *
def computable(u,j):
    t,fs,c,e,z,H,V,fr,s,q=u
    a=(1,-1,1,-1,0,0,0)
    b=(1,-1,-1,1,0,0,0)
    B=(a,b) if z[0] else (tuple(x+y for x,y in zip(a,b)),(0,0,1,-1,0,0,0))
    A=B+tuple((r,r,x[0])+x for r,(f,x) in zip([1,2,0] if e else [1,1,1],fr))
    sp=([(4,0),(4,0)] if z[0] else [(4,-1)])+[(fr[0][0],0)]
    if e:sp+=[(fr[1][0],e if e%4==1 else e//4)]
    else:sp+=[(f,0) for f,r in fr[1:]]
    dual=[0,1,2,3,4,5,6]
    if not z[0]:dual[2],dual[3]=3,2
    if e<0:dual[4],dual[6]=6,4
    Z,static=star_table(c,tuple(sp),A,H,V,s,j)
    return tensor(dual,Z),dual
def balanced(Qs,h,v,s,j):
    B=dot(v,v)
    r=j/s
    z=pe.rroot((r*r/4+1/(B*s))/Qs.d)
    return [(x+y*r/2,y*z) for x,y in zip(h,v)]
def simple_norm(a,K):
    return not ((2*a[0])%1 or K.norm(a)%1)
def quotient_check(K,U,d):
    D=K.unit([d[i] for i in U])
    return all(simple_norm(K.mul(D,K.inv(d[i])),K) for i in U)
def local(K,R,dual,d):
    # Check every nonempty fusion subcategory, not only X X^*.
    ans=[]
    for mask in range(64):
        U=[0]+[i for i in range(1,7) if mask>>(i-1)&1]
        if any(dual[j] not in U for j in U):continue
        if any(R[i][j][k] for i in U for j in U for k in I if k not in U):continue
        assert quotient_check(K,U,d)
        ans.append(tuple(U))
    for i in I:
        generator={k for k in I if R[i][dual[i]][k]}
        for U in ans:
            if generator<=set(U):
                value=K.mul(K.unit([d[k] for k in U]),K.inv(d[i]))
                assert simple_norm(value,K)
    return len(ans)
def full(u):
    t,fs,c,e,z,H,V,fr,s,q=u
    assert t in (('K',4,20,20,5,2,20),('R',4,20,20,8,40)) and c==5 and e in (-20,5)
    assert (s,q,V)==(Q(3,20),Q(2,5),(0,0,0,0,1,1,1))
    assert H[4:]==tuple(x*H[4] for x in (1,-2,1)) and abs(H[4])==Q(2,3)
    J=candidates(H,V,s)
    assert J==((4,) if H[4]>0 else (14,))
    for j in J:
        if (T:=check(H,V,s,j,(4,*fs))) and (n:=index(c,T)):
            assert n==6 and j==4
            # D/H_1=(1+u^6)/(1+u^2), u=(3+sqrt(5))/2.
            K=pe.Ring(5)
            ds=balanced(K,H,V,s,j)
            assert ds[4:]==[(14,6),(12,6),(14,6)]
            D=K.unit(ds)
            if t[0]=='K':
                y=K.mul(D,K.inv((30,10)))
                assert y==(21,9)
                assert y[1]%6
            else:
                # A rational, singleton extra row must have equal
                # coefficients on the two conjugate entries.
                y=K.mul(D,K.inv((40,0)))
                assert y==(27,12)
                assert fr[2][1] in ((0,-2,0,2),(0,-1,0,1))
                opts=[(r,z,w) for r,z,w in product(range(j+1),repeat=3)
                      if 1+14*(r+w)+12*z==y[0] and 6*(r+w+z)==y[1]]
                assert set(opts)=={(1,1,0),(0,1,1)}
def run():
    out,high=sweep()
    for u in high:full(u)
    localsets=Counter()
    proof=Counter()
    ordinary=Counter()
    for u,n,j in out:
        t,fs,c,e,z,H,V,fr,s,q=u
        if fs==(4,20,20):
            full(u)
            proof['20']+=1
            continue
        if fs==(4,16,80):
            assert (c,n,j)==(5,12,36)
            assert not check(H,V,s,j,(4,*fs))
            K=pe.Ring(c)
            ds=balanced(K,H,V,s,j)
            D=K.unit(ds)
            assert D==(296240,132480) and ds[4]==(104,46)
            assert K.norm(ds[4])==236 and K.norm(D)==3385600
            assert K.norm(K.mul(D,K.inv(ds[4])))==Q(846400,59)
            proof['80']+=1
            continue
        R,dual=computable(u,j)
        K=pe.Ring(c)
        d=balanced(K,H,V,s,j)
        assert check(H,V,s,j,(4,*fs))
        U=local(K,R,dual,d)
        localsets[fs,U]+=1
        if fs[0]==4:
            assert all(sorted(R[g][i] for i in range(4))==sorted(R[0][:4]) for g in range(4))
            assert all(R[g][i][i]==1 for g in range(4) for i in (4,5,6))
            assert all(R[g][g][0]==1 for g in range(4))
            halves=[(x/2,y/2) for x,y in d[4:]]
            assert all(simple_norm(v,K) and abs(K.norm(v))==1 for v in halves)
            assert all(R[i][j][k]==0 for i,j in combinations(range(4,7),2) for k in range(4))
            proof['units']+=1
        else:
            target=number(R)
            if fs==(6,6,12) and z[0]:
                assert target is not None and target[0]==32
                ordinary[fs,'Klein',target[0]]+=1
            else:
                assert target is None
                ordinary[fs,'Klein' if z[0] else 'C4',None]+=1
    print('Extra records by reason',proof)
    print('Every fusion subcategory passes, grouped by triple and subcategory count',localsets)
    print('Associative tables in the ordinary output',ordinary)
    assert proof==Counter({'20':18,'80':1,'units':6})
    assert sum(ordinary.values())==28 and len(ordinary)==6
if __name__=='__main__':run()
