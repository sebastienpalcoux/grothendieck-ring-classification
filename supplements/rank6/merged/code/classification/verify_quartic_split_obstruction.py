"""Check the exact polynomial, sign, residue, and row computations in the split quartic exclusion."""
from itertools import product
from sympy import Matrix, Poly, Rational, factor_list, rem, resultant, symbols

x = symbols('x')
P = x**4 - x**3 - 4*x**2 + 4*x + 1
units = [-1, x**3-3*x, x**2-3, x-1]
intervals = [(-196,-195), (-21,-20), (133,134), (182,183)]
roots = [(Rational(a,100), Rational(b,100)) for a,b in intervals]
assert all(Poly(P,x).count_roots(a,b)==1 for a,b in roots)
signs = []
for u in units:
    f = Poly(u,x)
    assert all(f.count_roots(a,b)==0 for a,b in roots)
    signs.append(''.join('+' if f.eval(a)>0 else '-' for a,b in roots))
    assert resultant(P,u,x)==1
assert signs == ['----','-+-+','+--+','--++']
positive = [bits for bits in product(range(2), repeat=4) if all(
    sum(b for b,s in zip(bits,signs) if s[j]=='-')%2==0 for j in range(4))]
assert positive==[(0,0,0,0),(0,1,1,1)]
assert rem(units[1]*units[2]*units[3],P,x)==2-x
assert resultant(P,x**3-x**2-1,x)==-9
assert rem((2-x)**4,x*x+x+2,x,modulus=3)==-1
assert factor_list(P,modulus=3)==(1,[(x*x+x-1,2)])
assert factor_list(P,modulus=5)==(1,[(x+1,4)])
zeta=symbols('zeta')
cyclo=zeta**8-zeta**7+zeta**5-zeta**4+zeta**3-zeta+1
def cyclo_reduce(f):
    return rem(f.expand(),cyclo,zeta)
assert cyclo_reduce(3*(zeta**8-zeta**7)**2-(2-zeta-zeta**14)*(zeta**5-zeta**10)**2)==0

# The residue field is F2[T]/(T^4+T+1), represented in its polynomial basis.
def mul(a,b):
    result=0
    while b:
        if b&1:
            result ^= a
        a <<= 1
        if a&16:
            a ^= 19
        b >>= 1
    return result

def square(a):
    return mul(a,a)

survivors=[]
for X,Q in product(range(16),repeat=2):
    if square(X)^square(Q)^X^Q^mul(X,Q)!=1:
        continue
    H,J=X^1,Q^1
    if mul(H,square(J))==mul(J,square(H)):
        survivors.append((X,Q))
assert survivors==[(1,1)]
assert [r for r in range(16) if square(r)==r]==[0,1]
d0=Matrix([1,3,5,3,4,2])
f=Matrix([0,1,1,0,2,0])
h=Matrix([0,0,1,1,0,0])
j=Matrix([0,0,0,0,0,1])
assert d0.dot(d0)==64
assert [d0.dot(a) for a in (f,h,j)]==[16,8,2]
assert [a.dot(a) for a in (f,h,j)]==[6,2,1]
print("Unit signs, squareclasses, local primes, cyclotomic square, and all 256 dyadic pairs verified.")
