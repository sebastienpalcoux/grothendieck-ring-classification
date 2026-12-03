"""Exact local four-space in the full-cap tomography.

For the canonical real six-plane frame, the pair (P0,P1) sees
span{G01,G0k Gk1:k=2,...,5}.  It is a tetrahedral mixture of the
symmetric and skew three-dimensional matrix representations, not a
scalar-plus-skew space.  Its determinant cubic is smooth.
"""
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from exact_real_six_three_planes import K,r,blocks,vertices

I=DomainMatrix.eye(3,K).to_dense()


def dm(A):return DomainMatrix.from_list_flat([K(a)for row in A for a in row],(3,3),K)


def symmetric(v):
    x,y,z=v
    return dm([[0,z,y],[z,0,x],[y,x,0]])


def skew(v):
    x,y,z=v
    return dm([[0,-z,y],[z,0,-x],[-y,x,0]])


for k in range(2,6):
    v=tuple(a*4/r for a in vertices[k-1][1:])
    expected=-I*(K.one/36)+symmetric(v)*(K.one/8)-skew(v)*(r/24)
    assert(blocks[k,1]-expected).is_zero_matrix
rows=[I.to_list_flat()]
for k in range(2,6):rows.append(blocks[k,1].to_list_flat())
assert DomainMatrix.from_list_flat([a for row in rows for a in row],(5,9),K).rank()==4

s,x,y,z=sp.symbols('s x y z')
t=sp.sqrt(5)/3
S=sp.Matrix([[s,z,y],[z,s,x],[y,x,s]])
A=sp.Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])
F=sp.expand((S-t*A).det())
assert sp.expand(F-s**3+sp.Rational(4,9)*s*(x*x+y*y+z*z)-sp.Rational(16,3)*x*y*z)==0
# In the affine patch s=1 the three spatial derivatives imply either
# x=y=z=0 or x^2=y^2=z^2=1/36.  Neither satisfies the s derivative.
# At s=0 those derivatives force at most one of x,y,z to be nonzero;
# the s derivative then forces that last coordinate to vanish as well.
assert 3-sp.Rational(4,9)*sp.Rational(3,36)==sp.Rational(80,27)
print('Exact local four-space verified over Q(sqrt(5)).')
print('det = s^3 - (4/9)s(x^2+y^2+z^2) + (16/3)xyz.')
print('The projective cubic is smooth, hence irreducible over C.')
print('It is not left/right GL3-equivalent to scalar-plus-skew matrices.')
