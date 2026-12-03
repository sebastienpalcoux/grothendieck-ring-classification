"""Compact exact formula for the six local cap-completion projectors.

All entries are in Q(sqrt(5)).  This is a local four-point completion,
not a solution of the fusion-category pentagon.
"""
from pathlib import Path
import sys
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from exact_real_six_three_planes import G,K,blocks
r=K.unit;z=K.zero;o=K.one

def matrix(rows):
    return DomainMatrix.from_list_flat([K.from_sympy(sp.sympify(x))for row in rows for x in row],(len(rows),len(rows[0])),K)

rr=sp.sqrt(5)
I3=DomainMatrix.eye(3,K).to_dense()
J=matrix([[1,0,0],[0,-1,0],[0,0,1]])
X1=matrix([[-2,0,3],[0,1,0],[-3,0,4]])
X2=matrix([[11-3*rr,12-6*rr,-15+9*rr],
           [-12-6*rr,5-3*rr,15+9*rr],
           [-3-3*rr,3-3*rr,8+6*rr]])*(o/K(8))
X3=matrix([[8+6*rr,15-9*rr,-15-9*rr],
           [3+3*rr,11-3*rr,-12-6*rr],
           [-3+3*rr,12-6*rr,5-3*rr]])*(o/K(8))
X=DomainMatrix.vstack(I3,X1,X2,X3,J*X2*J,J*X3*J).to_dense()
B=matrix([[35-5*rr,0,21-3*rr],[0,17+7*rr,0],[21-3*rr,0,14-2*rr]])*(o/K(132))
assert(B*(X.transpose()*X)-I3).is_zero_matrix
T=X*B*X.transpose()
perms=[(0,1,2,3,4,5),(0,1,2,5,3,4),(0,1,2,4,5,3),
       (0,1,3,5,4,2),(0,1,3,2,5,4),(0,1,4,3,5,2)]
transports=[I3,matrix([[0,1,0],[0,0,1],[1,0,0]]),
    matrix([[0,0,1],[1,0,0],[0,1,0]]),
    matrix([[0,0,1],[-1,0,0],[0,-1,0]]),
    matrix([[1,0,0],[0,-1,0],[0,0,-1]]),
    matrix([[0,-1,0],[0,0,1],[-1,0,0]])]
Os=[];Ts=[]
for perm,U in zip(perms,transports):
 O=DomainMatrix.from_list_flat([U.rep.getitem(a%3,b%3)
     if a//3==perm[b//3]else z for a in range(18)for b in range(18)],(18,18),K)
 Os.append(O);Ts.append(O*T*O.transpose())
