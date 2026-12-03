"""Exact spin-3/2 four-Kraus realization of the real cap rowspace.

This proves a linear-algebra fact about the canonical six-plane cap space;
it does not construct a fusion category.  Only real symmetric input
constraints are imposed, so the diagonal imaginary skew inputs remain free.
"""
from pathlib import Path
import sys,json,time
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from exact_real_six_three_planes import G,K as KR
I=sp.I;s3=sp.sqrt(3);s5=sp.sqrt(5)
K=sp.QQ.algebraic_field(I,s3,s5)
z=K.zero;o=K.one

ki=K.from_sympy(I);k3=K.from_sympy(s3);k5=K.from_sympy(s5)
kbar=-ki+k3+k5

def field(x):
    x=sp.sympify(x)
    if x.is_Rational:return K(x)
    if x==I:return ki
    if x==s3:return k3
    if x==s5:return k5
    if x==sp.sqrt(15):return k3*k5
    if x.is_Add:return sum((field(t)for t in x.args),z)
    if x.is_Mul:
        a=o
        for t in x.args:a=a*field(t)
        return a
    if x.is_Pow and x.exp.is_Integer:return field(x.base)**int(x.exp)
    return K.from_sympy(x)

def conj(x):
    a=z
    for c in x.to_list():a=a*kbar+K(c)
    return a

def dm(A):
    return DomainMatrix.from_list_flat([field(x) for row in A for x in row],(len(A),len(A[0])),K).to_dense()

def dagger(A):
    return DomainMatrix.from_list_flat([conj(A.rep.getitem(j,i))for i in range(A.shape[1])for j in range(A.shape[0])],(A.shape[1],A.shape[0]),K)

def tr(A):return sum((A.rep.getitem(i,i)for i in range(A.shape[0])),z)

def scale(A,c):return A*K.from_sympy(sp.sympify(c))

L=[dm([[-s3/2,0],[0,-sp.Rational(1,2)],[sp.Rational(1,2),0],[0,s3/2]]),
   dm([[I*s3/2,0],[0,I/2],[I/2,0],[0,I*s3/2]]),
   dm([[0,0],[1,0],[0,1],[0,0]])]
Lh=[dagger(A)for A in L]
E2=DomainMatrix.eye(2,K).to_dense();E4=DomainMatrix.eye(4,K).to_dense()
for a in range(3):
 for b in range(3):
  assert (Lh[a]*L[b]+Lh[b]*L[a]-E2*(K(2)if a==b else z)).is_zero_matrix

blocks={}
for i in range(6):
 for j in range(6):
  blocks[i,j]=dm([[KR.to_sympy(G.rep.getitem(3*i+a,3*j+b))for b in range(3)]for a in range(3)])

def cap_null(i,j):
    B=[blocks[i,j]]+[blocks[i,k]*blocks[k,j]for k in range(6)if k not in(i,j)]
    R=DomainMatrix.from_list_flat([A.rep.getitem(a,b)for A in B for a in range(3)for b in range(3)],(5,9),K)
    N=R.nullspace().to_dense()
    assert N.shape==(5,9)
    return [DomainMatrix.from_list_flat(N.to_list()[k],(3,3),K)for k in range(5)]

def connection_constraints(N):
    rows=[]
    for X in N:
     for p in range(2):
      for q in range(2):
       rows.append([sum((X.rep.getitem(a,b)*Lh[a].rep.getitem(p,v)*L[b].rep.getitem(w,q)
                         for a in range(3)for b in range(3)),z)
                    for v in range(4)for w in range(4)])
    return DomainMatrix.from_list_flat([x for row in rows for x in row],(len(rows),len(rows[0])),K).to_dense()

# V_0=I and V_i=sqrt(2) M_i.  These explicit matrices make the
# verifier independent of any numerical nullspace or saved checkpoint.
M1=dm([[s5,0,s3,0],[0,s5,0,-s3],[-s3,0,s5,0],[0,s3,0,s5]])*(K(1)/K(4))
M2=dm([
 [16*s5+6*I,-s3*(3+s5)+I*s3*(s5-3),-4*s3-2*I*s3*s5,-15+3*s5+I*(15+3*s5)],
 [s3*(3+s5)+I*s3*(s5-3),16*s5-18*I,9+3*s5+I*(9-3*s5),4*s3+2*I*s3*s5],
 [4*s3-2*I*s3*s5,-9-3*s5+I*(9-3*s5),16*s5+18*I,-s3*(3+s5)+I*s3*(s5-3)],
 [15-3*s5+I*(15+3*s5),-4*s3+2*I*s3*s5,s3*(3+s5)+I*s3*(s5-3),16*s5-6*I]
 ])*(K(1)/K(64))
Z=dm([[1,0,0,0],[0,-1,0,0],[0,0,1,0],[0,0,0,-1]])
M2bar=dagger(M2).transpose()
M=[E4,M1,M2,Z*M2bar*Z,M2bar,Z*M2*Z]
J4=dm([[0,0,0,1],[0,0,-1,0],[0,1,0,0],[-1,0,0,0]])
for j,A in enumerate(M):
 assert(dagger(A)*A-E4*(K(1)if j==0 else K(1)/K(2))).is_zero_matrix
 assert(A*J4-J4*dagger(A).transpose()).is_zero_matrix
print('Exact six unitary quaternionic connections verified.',flush=True)

for i in range(6):
 for j in range(i+1,6):
    A=dagger(M[i])*M[j]
    for X in cap_null(i,j):
      out=DomainMatrix.zeros((2,2),K).to_dense()
      for a in range(3):
       for b in range(3):
        out=out+(Lh[a]*A*L[b])*X.rep.getitem(a,b)
      assert out.is_zero_matrix,(i,j)
    F=DomainMatrix.from_list_flat([(Lh[a]*A*L[b]).rep.getitem(p,q)
          for p in range(2)for q in range(2)for a in range(3)for b in range(3)],(4,9),K)
    assert F.rank()==4
    print('Exact pair kernel and rank4',i,j,'verified',flush=True)

payload={'field':'Q(i,sqrt(3),sqrt(5))',
         'normalization':'V_0=I4; V_i=sqrt(2)*M_i for i=1,...,5',
         'M':[[[str(K.to_sympy(A.rep.getitem(a,b)))for b in range(4)]for a in range(4)]for A in M]}
Path(__file__).with_suffix('.json').write_text(json.dumps(payload,indent=2)+'\n')
print('PASS: exact global four-Kraus cap map; real rowspace rank 6+15*4=66.')
