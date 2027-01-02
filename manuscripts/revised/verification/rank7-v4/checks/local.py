"""Exact check of local and global Frobenius divisibility on all 33 rings.

Run after catalogue.py check.  Every eigenvalue certificate is recalculated.
Pass --tsv to reproduce the human-readable quotient table on standard output.
"""
from fractions import Fraction as Q
from collections import Counter
import sys
from common import BASE
sys.path.insert(0,str(BASE))
import catalogue as cat

I=range(7)


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def add(mats):
    return [[sum(row) for row in zip(*rows)] for rows in zip(*mats)]


def evaluate(A,pol):
    B=[[0]*7 for _ in I]
    for c in pol:
        B=cat.mm(A,B)
        for i in I:
            B[i][i]+=c
    return B


def reduce_rows(M,n):
    M=[list(map(Q,v)) for v in M]
    piv=[]
    for j in range(n):
        h=len(piv)
        i=next((i for i in range(h,len(M)) if M[i][j]),None)
        if i is None:continue
        M[i],M[h]=M[h],M[i]
        M[h]=[v/M[h][j] for v in M[h]]
        for i in range(len(M)):
            if i!=h and M[i][j]:
                M[i]=[x-M[i][j]*y for x,y in zip(M[i],M[h])]
        piv.append(j)
    assert not any(any(v[:n]) for v in M[len(piv):])
    return M,piv


def inverse(A):
    n=len(A)
    M,piv=reduce_rows([v+w for v,w in zip(A,eye(n))],n)
    assert len(piv)==n
    B=[v[n:] for v in M]
    assert cat.mm(A,B)==eye(n)
    return B


def restrict(nm,pol):
    """Recover the rational span of the Galois orbit of the Perron vector."""
    equations=[]
    for A,p in zip(nm,pol,strict=True):
        cat.perron(A,p)
        equations.extend(evaluate(A,p))
    M,piv=reduce_rows(equations,7)
    free=[j for j in I if j not in piv]
    # At least the largest individual field degree is forced by conjugation.
    # Equality checks that no other characters lie on this joint space.
    assert len(free)==max(len(p)-1 for p in pol)
    U=eye(7)
    for i,j in enumerate(piv):
        U[j]=[-x for x in M[i]]
    U=[[v[j] for j in free] for v in U]
    out=[]
    for A in nm:
        AU=cat.mm(A,U)
        B=[AU[j] for j in free]
        assert AU==cat.mm(U,B)
        out.append(B)
    return out


def characteristic(A):
    """Newton sums in the field of rational numbers."""
    n=len(A)
    B=eye(n)
    tr=[0]
    f=[Q(1)]
    for i in range(1,n+1):
        B=cat.mm(A,B)
        tr.append(sum(B[j][j] for j in range(n)))
        f.append(-sum(f[j]*tr[i-j] for j in range(i))/Q(i))
    return tuple(f)


def text(v):
    return ','.join(map(str,v))


def verify(table=False):
    if table:
        print('row','id','label','support_closure','grade_order','simple_minpoly',
              'local_quotient_charpoly','adjoint_quotient_charpoly',
              'global_quotient_charpoly','D_over_square_integral',sep='\t')
    count=Counter()
    square=[]
    for item in cat.load():
        nr=item['number']
        N=item['N']
        star=item['duality']
        polys=item['simple_FPdim_minpolys']
        A=restrict(N,polys)
        squares=[cat.mm(x,x) for x in A]
        D=add(squares)
        adj=tuple(item['adjoint_subring'])
        Ad=add([squares[j] for j in adj])
        g=len(item['grading_components'])
        assert D==add([Ad]*g)
        for i in I:
            loc=cat.closure(N,star,[j for j,x in enumerate(N[i][star[i]]) if x])
            assert set(loc)<=set(adj)
            inv=inverse(A[i])
            e=add([squares[j] for j in loc])
            F=[characteristic(cat.mm(m,inv)) for m in (e,Ad,D)]
            assert all(x.denominator==1 for f in F for x in f)
            sq=all(x.denominator==1 for x in characteristic(cat.mm(cat.mm(D,inv),inv)))
            if not sq:square.append((nr,i))
            count['simples']+=1
            if len(loc)<7:count['proper local']+=1
            if len(loc)<len(adj):count['smaller than adjoint']+=1
            if table:
                print(nr,item['id'],i,text(loc),g,text(polys[i]),*map(text,F),int(sq),sep='\t')
    if not table:
        print('Frobenius quotients (local, adjoint, global)',dict(count))
        print('Stronger square condition fails',len(square),'times on rows',sorted(set(x[0] for x in square)))
    assert count=={'simples':231, 'proper local':157,'smaller than adjoint':111}
    assert len(square)==41 and {x[0] for x in square}=={7,12,14,15,18,19,20,22,24,25,26,27,28,31,33}

if __name__=='__main__':verify('--tsv' in sys.argv)
