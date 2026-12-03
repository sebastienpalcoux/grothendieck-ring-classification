"""Check the cyclotomic phases of the charge-zero Weil intertwiner."""
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

K = QQ.cyclotomic_field(5)
q = K.unit
u = q + q**4 - q**2 - q**3

def matrix(f):
    return DomainMatrix.from_list_flat([f(i, j) for i in range(5) for j in range(5)], (5, 5), K)

I = matrix(lambda i, j: K.one if i == j else K.zero)
F = matrix(lambda i, j: -q**(2*i*i - i*j)/u)
z = matrix(lambda i, j: q**(-j) if i == j else K.zero)
y = matrix(lambda i, j: q**(j-3) if i == (j-1)%5 else K.zero)
shift = matrix(lambda i, j: K.one if i == (j+1)%5 else K.zero)
assert (F**3-I).is_zero_matrix
assert sum((F.rep.getitem(i,i) for i in range(5)),K.zero) == -K.one
assert (F*z-y*F).is_zero_matrix
assert (F*y-shift*F).is_zero_matrix
assert (shift*y*z-I*q**2).is_zero_matrix
assert (z*y-y*z*q).is_zero_matrix
for k in range(5):
    assert q**(k*k-(k+1)**2)==q**(-1-2*k)
assert q**(2-1-2*(-1)) == q**3
print("Exact fifth-cyclotomic checks passed for both conjugations, F^3, its trace, and the charge phases.")
