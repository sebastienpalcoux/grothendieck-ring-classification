"""Exact Z(zeta_48) verification of the relative lift of rho^2 in the half-E6 boundary."""
from verify_ising_boundary import *

# The absolute label and all possible neutral decorations (they have equal dimensions).
decs={}
for j in range(40):
    if not bigbranch[:,j].any():continue
    ds=[b for b in range(10) if exps[j]==hphase[b] and
        np.array_equal(bigbranch[:,j],hbranch[:,b])]
    assert ds
    decs[j]=ds
assert len(decs)==20
def lifts(vec,k=0):
    if k==10:
        if not any(vec):yield []
        return
    img=hbranch[:,k];pos=img>0
    for n in range(1+int(min(vec[pos]//img[pos]))):
        for tail in lifts(vec-n*img,k+1):yield [n]+tail
for j, candidates in decs.items():
    decompositions = [tuple(i for i, n in enumerate(v) for _ in range(n))
                      for v in lifts(bigbranch[:, j])
                      if all(not n or hphase[i] == exps[j] for i, n in enumerate(v))]
    assert set(decompositions) == {(i,) for i in candidates}
opts=list(lifts(np.array([1,1,2])))
assert len(opts) == 31
def eq(a,b):return np.array_equal(a,b)
def square(a):return mul(a,a)
passed=[]
for raw in opts:
    if raw[3]!=raw[4]:continue
    coeff=np.array(raw,dtype=np.int64)
    ok=True
    for j,ds in decs.items():
        b=ds[0];r=hs[0,b];U=mul(E[0,j],Dhalf);V=48*r;C=coeff@hs[:,b]
        if not eq(mul(square(C),mul(U,V-U)),mul(square(r),square(V-2*U))):ok=False;break
    if ok:passed.append(tuple(np.flatnonzero(coeff)))
assert passed==[(7,8),(2,9)],passed
for seq in passed:
    opts_s=list(range(2,7))
    for j in (2,26,30):
        b=decs[j][0];r=hs[0,b];U=mul(E[0,j],Dhalf);V=48*r
        C=sum((hs[i,b] for i in seq),0*one)
        L=mul(r,E[30,j])-mul(hs[5,b],E[0,j])
        go=[]
        for s in opts_s:
            M=mul(hs[s,b],E[0,j])
            if (eq(mul(U,square(L)),mul(V-U,square(M))) and
                eq(mul(r,square(L)-square(M)),mul(C,mul(L,M)))):
                go.append(s)
        opts_s=go
    assert opts_s==([] if seq==(7,8) else [2]),(seq,opts_s)
print(len(opts),"positive lifts tested. The only surviving coefficient is X1 + W.")
