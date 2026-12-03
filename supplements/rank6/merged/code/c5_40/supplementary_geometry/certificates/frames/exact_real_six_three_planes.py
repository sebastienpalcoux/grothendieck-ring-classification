"""Exact real six-plane Naimark frame over Q(sqrt(5)).

This gives a rank10 projection on R^18 with six rank3 diagonal blocks;
its complement has rank8.  The normalized compressions are the real
EITFF(10,6,3) and EITFF(8,6,3) used in the V cap equations.
No numerical eigenspaces or group enumeration are required.
"""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

K=sp.QQ.algebraic_field(sp.sqrt(5));r=K.unit;zero=K.zero;one=K.one


def mul(p,q):
    a,b,c,d=p;e,f,g,h=q
    return(a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
           a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def conj(p):return(p[0],-p[1],-p[2],-p[3])


def spin1(p):
    a,b,c,d=p
    return[[a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c)],
           [2*(b*c+a*d),a*a-b*b+c*c-d*d,2*(c*d-a*b)],
           [2*(b*d-a*c),2*(c*d+a*b),a*a-b*b-c*c+d*d]]


vertices=[(one,zero,zero,zero)]+[
    (-one/4,s*r/4,t*r/4,s*t*r/4)for s,t in((1,1),(1,-1),(-1,1),(-1,-1))]
assert all(mul(conj(q),q)==(one,zero,zero,zero)for q in vertices)
blocks={}
for i in range(6):
    for j in range(6):
        if i==j:A=spin1((one,zero,zero,zero))
        elif i==0 or j==0:A=spin1((one,zero,zero,zero));A=[[2*a/5 for a in row]for row in A]
        else:
            a=mul(conj(vertices[i-1]),vertices[j-1])
            a=(2*one/5+3*a[0]/5,3*a[1]/5,3*a[2]/5,3*a[3]/5)
            A=spin1(a)
        blocks[i,j]=DomainMatrix.from_list_flat([5*a/9 for row in A for a in row],(3,3),K)
G=DomainMatrix.from_list_flat([blocks[i//3,j//3].rep.getitem(i%3,j%3)
                              for i in range(18)for j in range(18)],(18,18),K)
I=DomainMatrix.eye(18,K).to_dense()
Q=I-G
assert(G*G-G).is_zero_matrix and(G-G.transpose()).is_zero_matrix
assert sum((G.rep.getitem(i,i)for i in range(18)),zero)==K(10)
assert(Q*Q-Q).is_zero_matrix
for i in range(6):
    for j in range(6):
        if i!=j:
            assert(blocks[i,j]*blocks[j,i]-DomainMatrix.eye(3,K)*(K(4)/81)).is_zero_matrix


def five_trace(sequence,dimension):
    A=DomainMatrix.eye(3,K)
    for i,j in zip(sequence,sequence[1:]+sequence[:1]):
        B=blocks[i,j]if dimension==10 else -blocks[i,j]
        A=A*B
    scale=K(9)/K(5 if dimension==10 else 4)
    return scale**5*sum((A.rep.getitem(i,i)for i in range(3)),zero)


if __name__=='__main__':
    print('Exact rank10/rank8 Naimark pair over Q(sqrt(5)) verified.')
    for dimension in(8,10):
        a=five_trace([0,1,2,3,4],dimension)
        b=five_trace([0,1,2,4,3],dimension)
        assert a!=b
        print('Dimension',dimension,'five-projector traces:',K.to_sympy(a),K.to_sympy(b))
    print('An odd label permutation changes an orthogonal-congruence invariant.')
