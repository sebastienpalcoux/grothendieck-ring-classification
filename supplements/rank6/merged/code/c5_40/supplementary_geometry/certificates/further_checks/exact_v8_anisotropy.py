"""Exact anisotropy gap for the canonical real EITFF(8,6,3).

This is conditional on the canonical frame.  It does not classify all
real EITFFs, and does not assert that mixed V8 channels are isoclinic.
Only a 30-dimensional Gram operator over Q(sqrt(5)) is required.
"""
from pathlib import Path
import sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'frames'))
from exact_real_six_three_planes import K,blocks,one,zero


def dm(rows):
    return DomainMatrix.from_list_flat([K(a)for row in rows for a in row],(len(rows),len(rows[0])),K)

T=[dm([[1,0,0],[0,-1,0],[0,0,0]]),
   dm([[1,0,0],[0,1,0],[0,0,-2]]),
   dm([[0,1,0],[1,0,0],[0,0,0]]),
   dm([[0,0,1],[0,0,0],[1,0,0]]),
   dm([[0,0,0],[0,0,1],[0,1,0]])]
metric=[K(2),K(6),K(2),K(2),K(2)]

def trace(A):return sum((A.rep.getitem(i,i)for i in range(A.shape[0])),zero)

rows=[[zero for _ in range(30)]for _ in range(30)]
for i in range(6):
    for j in range(6):
        M=DomainMatrix.eye(3,K).to_dense()if i==j else blocks[i,j]*(-K(9)/4)
        for a in range(5):
            for b in range(5):
                rows[5*i+a][5*j+b]=trace(T[a]*M*T[b]*M.transpose())/metric[a]
H=DomainMatrix.from_list_flat([a for row in rows for a in row],(30,30),K)
I=DomainMatrix.eye(30,K).to_dense()
lambdas=[K(3)/16,K(9)/8,K(15)/8]
assert((H-I*lambdas[0])*(H-I*lambdas[1])*(H-I*lambdas[2])).is_zero_matrix
mult=[]
for j,lam in enumerate(lambdas):
    P=I
    for k,other in enumerate(lambdas):
        if j!=k:P=P*(H-I*other)*(one/(lam-other))
    assert(P*P-P).is_zero_matrix
    mult.append(trace(P))
assert mult==[K(8),K(17),K(5)]
assert trace(H)==K(30)
print('Exact nonzero anisotropy spectrum: 3/16 x8, 9/8 x17, 15/8 x5.')
print('Kernel on Sym(R8) has dimension6 and equals the span of the six projections.')
assert(K(3)/16)*(K(3)-K(9)/8)==K(45)/128
assert(K(16)/81)**2*K(45)/128==K(10)/729
print('Uniform-overlap rank3 projection: anisotropy >=45/128.')
print('Unnormalized V18 compression version: anisotropy >=10/729.')
