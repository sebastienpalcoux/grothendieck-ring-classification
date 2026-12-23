#!/usr/bin/env python3
"""Verify the new block, sector, symmetry and induction statements.

Run verify.py first, or keep the supplied exact certificates beside this file.
Python 3.10+, standard library only. No floating point arithmetic.
"""
import json
from pathlib import Path
from collections import Counter
from fractions import Fraction
from math import gcd, lcm
from itertools import product
from verify import (Cyclo, Double, classes, closure, generators, order, cent, conj,
                    inv, cname, compose, power, vp, crt, normalizer, sign, parts,
                    components, check_unitary, mm)
from check_modular import Compact, word

if not __debug__:
    raise SystemExit("The checks require assertions.")
here=Path(__file__).resolve().parent
counts=Counter()


class BundleData(Double):
    """Form labels and ordinary tables in a common ambient cyclotomic field."""
    def __init__(self,G,K):
        self.G,self.K,self.n,self.E=G,K,len(G),K.n
        self.reps,self.cl,self.rep,self.by=classes(G)
        self.tables={x:self.ordinary(cent(G,x)) for x in self.reps}
        self.lab=[(x,a) for x in self.reps for a in self.tables[x].X]
        self.r=len(self.lab)
        self.I=list(range(self.r))
        self.dims=[len(self.cl[x])*self.tables[x].deg[a] for x,a in self.lab]
        self.names=[cname(x)+"|"+a for x,a in self.lab]
        self.tw=[K.roots.index(K.div(self.tables[x].X[a][x],self.tables[x].deg[a]))
                 for x,a in self.lab]


def complementary(M, p, P, other):
    """Use the join, obtained with no V matrix, to test the rank identity."""
    K=M.K
    adjacent=[{i} for i in M.I]
    for classes_q in other:
        for b in classes_q:
            for i in b:
                adjacent[i].update(b)
    unseen=set(M.I)
    Q=[]
    while unseen:
        A={min(unseen)}
        while True:
            above=set.union(*(adjacent[i] for i in A))
            if above==A: break
            A=above
        Q.append(A)
        unseen-=A
    assert parts(components(M.action(1-crt(M.E,p)),K))==parts(Q)
    B0=next(B for B in P if 0 in B)
    A0=next(A for A in Q if 0 in A)
    flags=[len(B0)==len(Q),len(A0)==len(P),len(set(B0)&A0)==1,
           all(len(set(B)&A)==1 for B in P for A in Q)]
    assert len(set(flags))==1
    for B,A in product(P,Q):
        overlap=K.sum(K.mul(M.S[i][j],K.bar(M.S[i][j])) for i in B for j in A)
        assert overlap==K.num(len(set(B)&A)*M.n**2)
        counts["complementary_cells"]+=1


def test_phases(M,p,W,B,facts):
    K=M.K
    e=crt(M.E,p)
    a=facts['phase_anchor']
    if len(B)==1:
        assert facts['phase_order']==1
        return
    zeta=M.E//facts['phase_modulus']
    T={i:M.tw[i]*e%M.E for i in B}
    Z={g["target"]:{i:k*zeta for i,k in zip(B,g["exponents"])}
            for g in facts["phase_vectors"]}
    d=facts["defect"]
    top={i for i in B if vp(M.n//M.dims[i],p)==d}
    assert (len(top)==len(Z) or facts['mass']!='1')
    for g,z in Z.items():
        assert z[a]==0
        q=T[g]-T[a]
        perm={}
        for i in B:
            # W e_k is carried to a multiple of W e_l; compare all coordinates.
            matches=[l for l in B if all(
                K.mul(K.z(z[t]), K.mul(W[t][i],W[a][l]))==K.mul(W[t][l],W[a][i])
                for t in B)]
            l,=matches
            perm[i]=l
            assert vp(M.dims[i],p)==vp(M.dims[l],p)
            assert (T[l]-T[i]+z[i]-q)%M.E==0
            assert K.mul(W[a][i],W[a][i])==K.mul(K.z(2*q+z[g]),K.mul(W[a][l],W[a][l]))
            for h in Z:
                assert (Z[h][l]-Z[h][i]-Z[h][g])%M.E==0
            counts["phase_label_tests"]+=1
        assert set(perm.values())==set(B) and perm[a]==g
        for h in Z:
            assert z[h]==Z[h][g] and perm[h] in Z
            assert (T[perm[h]]-T[a]-q-T[h]+T[a]+z[h])%M.E==0
    grade={i:tuple(z[i] for z in Z.values()) for i in B}
    assert len(set(grade.values()))==len(Z)
    for eta in set(grade.values()):
        cells=[i for i in B if grade[i]==eta]
        assert K.scale(len(Z),K.sum(K.mul(W[i][a],K.bar(W[i][a])) for i in cells))==K.num(M.n*M.n)
        assert sum(Fraction(1,p**(2*vp(M.n//M.dims[i],p))) for i in cells)<=Fraction(1,len(Z))
        counts["graded_masses"]+=1


def verify_sections(M,p,W):
    K=M.K
    e=crt(M.E,p)
    grades=[M.rep[power(g,e)] for g,a in M.lab]
    for i,(g,a) in enumerate(M.lab):
        J=M.tables[g]
        rhs=Counter()
        lhs=Counter()
        for j in M.I:
            v=W[i][j]
            grade=grades[j]
            lhs[grade]=K.add(lhs.get(grade,K.zero),K.mul(v,K.bar(v)))
        for t in J.H:
            v=J.X[a][t]
            grade=M.rep[power(t,e)]
            rhs[grade]=K.add(rhs.get(grade,K.zero),K.mul(v,K.bar(v)))
        for c in set(grades):
            assert K.scale(len(J.H),lhs[c])==K.scale(M.n*M.n,rhs.get(c,K.zero))
            counts["sector_norms"]+=1


def corresponding(M,p,key,B):
    # Recompute the normalizer sectors, not just the total height counts.
    s,b=key
    H=M.tables[s]
    D=H.defect_group(b,p)
    d=vp(len(D),p)
    e=crt(M.E,p)
    assert {M.rep[power(M.lab[i][0],e)] for i in B}=={M.rep[u] for u in D}
    original=Counter((M.lab[i][0],M.tw[i]) for i in B if vp(M.n//M.dims[i],p)==d)
    R,bp=M.correspondent(H,b,D,p)
    eb=R.idem(bp,p)
    other=Counter()
    K=M.K
    for u in R.reps:
        if power(u,e)!=u:
            continue
        L=M.ordinary(cent(R.H,u))
        for a in L.X:
            if L.acts(eb,a,p) and vp(len(L.H)//L.deg[a],p)==d:
                g=compose(s,u)
                theta=K.roots.index(K.div(L.X[a][g],L.deg[a]))
                other[M.rep[g],theta]+=1
    assert original==other
    counts["support_and_sector_twist_pairs"]+=1


def branching(big,small):
    K=big.K
    M=[[0]*small.r for i in big.I]
    for i,(g,a) in enumerate(big.lab):
        for y,(t,b) in enumerate(small.lab):
            if big.rep[t]!=g:
                continue
            # Character of the fiber over t, then restrict to C_N(t).
            h=inv(big.by[t])
            chi=big.tables[g].X[a]
            L=small.tables[t]
            v=K.sum(K.mul(K.bar(L.X[b][x]),chi[conj(h,x)]) for x in L.H)
            w=K.div(v,len(L.H))
            assert w[0]>=0 and w==K.num(w[0])
            M[i][y]=w[0]
            if w[0]:
                assert small.tw[y]==big.tw[i]
    return M


def intertwines(M,S,T,n,m,K):
    B=[[K.num(x) for x in row] for row in M]
    left=mm(S,B,K)
    right=mm(B,T,K)
    assert all(K.scale(m,l)==K.scale(n,r) for x,y in zip(left,right) for l,r in zip(x,y))


def transport(small,a,y):
    t,b=small.lab[y]
    v=conj(a,t)
    w=small.rep[v]
    h=compose(inv(small.by[v]),a)
    L,R=small.tables[t],small.tables[w]
    c,=[z for z in R.X if all(L.X[b][x]==R.X[z][conj(h,x)] for x in L.H)]
    return small.lab.index((w,c))


def quotient(big,small,p,W):
    G,N,K=big.G,small.G,big.K
    q=len(G)//len(N)
    assert q==p**vp(q,p)
    assert all(conj(g,n) in N for n in N for g in G)
    e=crt(K.n,p)
    M=branching(big,small)
    Sd=small.S=small.global_s()
    Wd=small.word(e)
    intertwines(M,big.S,Sd,len(G),len(N),K)
    intertwines(M,W,Wd,len(G),len(N),K)
    blocks=components(W,K)
    bb=components(Wd,K)
    act={g:[transport(small,g,y) for y in small.I] for g in G}
    ocnt=0
    for b in bb:
        orbit={tuple(sorted(act[g][y] for y in b)) for g in G}
        L=q//len(orbit)
        if tuple(b)!=min(orbit):
            continue
        ocnt+=1
        neutral={i for i in big.I if any(M[i][y] for y in b)}
        B,=[B for B in blocks if set(B)&neutral]
        assert set(B)&{i for i in big.I if big.lab[i][0] in N}==neutral
        du={i:vp(big.n//big.dims[i],p) for i in B}
        dd={y:vp(small.n//small.dims[y],p) for y in b}
        up,down=max(du.values()),max(dd.values())
        assert up==down+vp(L,p)
        assert sum(Fraction(1,p**(2*du[i])) for i in neutral)==sum(
               Fraction(1,L*p**(2*dd[y])) for y in b)
        for i in neutral:
            y=next(y for y in b if M[i][y])
            J=q//len({act[g][y] for g in G})
            assert [z for z in small.I if M[i][z]]==sorted({act[g][y] for g in G})
            assert up-du[i]==down-dd[y]+vp(L//J,p)+vp(M[i][y],p)
            if M[i][y]>1:
                counts["nonlinear_multiplicity_rows"]+=1
            counts["neutral_rows"]+=1
        counts["condensation_orbits"]+=1
    assert ocnt==len(blocks)
    counts["quotient_markings"]+=1


def doubles():
    mats=json.loads((here/"matrices.json").read_text())
    details=json.loads((here/"blocks.json").read_text())["doubles"]
    for name,ref in mats.items():
        K=Compact(ref["E"])
        M=BundleData(closure(generators(name)),K)
        assert M.names==ref["labels"]
        M.S=[[tuple(a) for a in row] for row in ref["S"]]
        data={case["prime"]:case["blocks"] for case in details[name]["cases"]}
        allparts={p:[row["indices"] for row in facts] for p,facts in data.items()}
        for p,facts in data.items():
            W=[[tuple(a) for a in row] for row in ref["W"][str(p)]]
            P=allparts[p]
            complementary(M,p,P,[v for q,v in allparts.items() if q!=p])
            verify_sections(M,p,W)
            for key,B in M.bonnafe(p).items():
                corresponding(M,p,key,B)
            for row in facts:
                test_phases(M,p,W,row["indices"],row)
            kernels=[]
            if p==2 and name in ("S3","S4","S5"):
                kernels.append(tuple(x for x in M.G if sign(x)==1))
            if p==2 and name in ("D8","D16"):
                kernels.extend([tuple(x for x in M.G if len(cent(M.G,x))==len(M.G)),
                                tuple(x for x in M.G if order(x)>2 or len(cent(M.G,x))==len(M.G))])
            if name=="C6":
                kernels.append(tuple(x for x in M.G if order(x)%p!=0))
            if name=="D30" and p==2:
                kernels.append(tuple(x for x in M.G if order(x)%2!=0))
            if name=="A4" and p==3:
                kernels.append(tuple(x for x in M.G if order(x)%3!=0))
            for N in kernels:
                quotient(M,BundleData(N,K),p,W)
        for method in (K.scale,K.add,K.mul,K.bar,K.red,K.div,Double.ordinary):
            method.cache_clear()



def non_group_examples():
    # Ising x reverse Ising, local category labels 1, fermion, e, m.
    K=Compact(16)
    d=K.add(K.z(2),K.z(-2))
    assert K.mul(d,d)==K.num(2)
    S=[[K.one,K.one,d],[K.one,K.one,K.scale(-1,d)],[d,K.scale(-1,d),K.zero]]
    tw=[0,8,1]
    pairs=list(product(range(3),repeat=2))
    C=[[K.mul(S[a][c],S[b][d_]) for c,d_ in pairs] for a,b in pairs]
    tc=[(tw[a]-tw[b])%16 for a,b in pairs]
    D=[[K.num(z) for z in row] for row in
       ((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1))]
    td=[0,8,0,0]
    branch=[[0],[1],[],[1],[0],[],[],[],[2,3]]
    M=[[int(y in row) for y in range(4)] for row in branch]
    intertwines(M,C,D,4,2,K)
    assert all(tc[i]==td[j] for i,row in enumerate(M) for j,x in enumerate(row) if x)
    assert components(C,K)==[list(range(9))] and components(D,K)==[list(range(4))]
    # The two twists have 2-power order, so the local W has the same norms as S.
    assert all(K.sum(K.mul(C[i][a],K.bar(C[i][a])) for i in range(9) if branch[i])
               ==K.num(8) for a in (0,1,3,4))
    assert K.mul(C[8][0],C[8][0])==K.num(4)
    dsq=[(2 if a==2 else 1)*(2 if b==2 else 1) for a,b in pairs]
    twice_height=[vp(t,2) for t in dsq]
    assert Counter(twice_height)=={0:4,1:4,2:1}
    assert sum(Fraction(t,16) for t in dsq)==1
    assert all(twice_height[i]==2*vp(len(branch[i]),2) for i in range(9) if branch[i])
    print("PASS  Ising product, two fixed and two exchanged simples, 5 neutral labels.")

    # SU(2)_8, local category the product of two Fibonacci subcategories.
    K=Compact(40)
    f=K.add(K.z(4),K.z(-4))
    assert K.mul(f,f)==K.add(f,K.one)
    sqrt5=K.add(K.scale(2,f),K.num(-1))
    assert K.mul(sqrt5,sqrt5)==K.num(5)
    labels=range(1,10)
    C=[[K.mul(sqrt5,K.add(K.z(10-2*i*j),K.scale(-1,K.z(10+2*i*j))))
        for j in labels] for i in labels]        # denominator 10
    tc=[(j*j-1)%40 for j in labels]
    pairs=[(0,0),(1,1),(1,0),(0,1)]
    S=[[K.one,f],[f,K.num(-1)]]
    D=[[K.mul(K.add(K.num(3),K.scale(-1,f)),K.mul(S[a][c],S[b][d_]))
        for c,d_ in pairs] for a,b in pairs]     # denominator 5
    td=[(24*(a+b))%40 for a,b in pairs]
    branch=[[0],[],[1],[],[2,3],[],[1],[],[0]]
    M=[[int(y in row) for y in range(4)] for row in branch]
    check_unitary(C,10,K)
    check_unitary(D,5,K)
    assert all(tc[i]==td[j] for i,row in enumerate(M) for j,x in enumerate(row) if x)
    intertwines(M,C,D,10,5,K)
    for p in (2,5):
        e=crt(40,p)
        A=word(K,labels,e)
        W=[[A[i,j] for j in labels] for i in labels]
        # Directly form the local word on the two Fibonacci factors together.
        V=[[K.sum(K.mul(K.z(-e*(td[i]+td[j]+td[t])), K.mul(D[i][t],K.bar(D[j][t])))
                   for t in range(4)) for j in range(4)] for i in range(4)]
        check_unitary(V,25,K)
        intertwines(M,W,V,20,25,K)
        B=[[i+1 for i in part] for part in components(W,K)]
        if p==2:
            assert B==[[1,4,6,9],[2,3,7,8],[5]]
            assert components(V,K)==[[0],[1],[2],[3]]
        else:
            assert B==[[1,3,5,7,9],[2,6],[4,8]]
            assert components(V,K)==[list(range(4))]
    print("PASS  SU(2) level 8 branching, twists and local matrices at 2 and 5.")



if __name__=="__main__":
    non_group_examples()
    doubles()
    print("PASS  Double certificates and induced sector and twist tests.")
    for key in sorted(counts):
        print(" ",key,counts[key])
