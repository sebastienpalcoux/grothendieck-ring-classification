"""Exact five-point representations over Q(zeta_30) for the C5+40 candidate."""
from pathlib import Path
from runpy import run_path
from sympy import Poly,Symbol
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.matrices.ddm import DDM
here=Path(__file__).resolve().parent
prereq=next(p for p in [here/'verify_near_three_channels.py',here/'source/classification/verify_near_three_channels.py'] if p.exists())
s=run_path(str(prereq))
a,b,c,e=(s[k] for k in ('a','b','c','e'))
K=s['field'];zero=K.zero;one=K.one
def z(n):return s['roots'][n%30]
def sqrt_pos(x):
    if x==one:return one
    p=Poly.from_dict({(2,):one,(0,):-x},(Symbol('X'),),domain=K)
    polys=p.factor_list()[1]
    assert len(polys)==2 and all(f.degree()==1 for f,t in polys)
    roots=[-f.rep.to_list()[1]/f.rep.to_list()[0] for f,t in polys]
    y=next(y for y in roots if s['positive'](y))
    assert y*y==x
    return y

def matrix(v):return DM.from_rep(DDM(v,(len(v),len(v[0])),K)).to_sparse()
def diag(v):return matrix([[x if j==k else zero for k in range(len(v))] for j,x in enumerate(v)])
def trace(x):return sum(x.to_list()[i][i] for i in range(x.shape[0]))
def model(name,E):
    states=[(i,k) for k,L in E.items() for i in L];n=len(states);index={v:j for j,v in enumerate(states)}
    p={};blockB={}
    for k,L in E.items():
        O=s['overlaps'](L,1)
        h={i:z(2*i-k)*sum(z(j)*O[i,j] for j in L) for i in L}
        sign=1 if len(L)==2 or sum(h.values())==-one else -1
        p[k]={i:(one+sign*h[i])/K(2) for i in L}
        assert sum(p[k].values())==one and all(s['positive'](v) for v in p[k].values())
        H=matrix([[sign*(2*p[k][j]-(i==j)*one) for j in L] for i in L])
        ident=diag([one]*len(L));A=diag([z(i) for i in L]);B=H*A*H
        assert H*H==ident and A*B*A==H.scalarmul(z(k))
        blockB[k]=B.to_list()
    normes={a:one}
    while len(normes)<len(E):
        for k in list(normes):
            for i in E[k]:
                if i not in normes:normes[i]=normes[k]*p[k][i]/p[i][k]
    J=[[zero]*n for _ in range(n)];bb=[[zero]*n for _ in range(n)]
    for j,(i,k) in enumerate(states):
        negative = i==k or {i,k}=={b,e} or (name==7 and {i,k}=={b,c})
        sign=-1 if negative else 1
        J[index[k,i]][j]=sign*sqrt_pos(normes[k]*p[k][i]/(normes[i]*p[i][k]))
        for v,(u,w) in enumerate(states):
            if w==k:bb[j][v]=blockB[k][E[k].index(i)][E[k].index(u)]
    J=matrix(J);B=matrix(bb);A=diag([z(i) for i,k in states]);D=diag([z(k) for i,k in states]);I=diag([one]*n)
    C=J*B*J
    assert J*J==I and J*A*J==D
    gens=[A,B,C,D]
    for i in range(4):
        for j in range(i+1,4):
            X,Y=gens[i],gens[j]
            assert (X*Y*X==Y*X*Y) if j==i+1 else (X*Y==Y*X)
    rot=A*B*C*D
    assert rot*A*B*C*A*B*A==J and rot**5==I
    assert A*B*C*D*D*C*B*A==I and A*A==(C*D)**3
    return trace(rot),trace(rot*rot),trace(J)

W12=model(12,{a:(a,c,e),b:(b,c,e),c:(a,b,c),e:(a,b,e)})
Wc=model(7,{a:(b,c),b:(a,c),c:(a,b,c)})
We=model(7,{a:(b,e),b:(a,e),e:(a,b,e)})
co=[8,4,4]
totals=[sum(k*q[i] for k,q in zip(co,[W12,Wc,We])) for i in range(3)]
assert totals==[K(12)-4*s['sqrt5'],K(12)+4*s['sqrt5'],K(-40)]
print('Verified the three B5 representations, all adjacent and disjoint braid relations, the reversal, the fifth powers, and both rotation traces.')
