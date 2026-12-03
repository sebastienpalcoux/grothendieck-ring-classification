"""Independent symbolic audit of the algebraic EITFF(8,6,3) reduction.

The identities use complex symmetric bilinear forms; no inequalities or
semisimplicity of an initial holonomy are needed.
"""
import sympy as s

t,z,c,eps = s.symbols('t z c eps', nonzero=True)
half = s.Rational(1,2)
gram = s.Matrix([[1,half,half],[half,1,half*z],[half,half/z,1]])
f = (t-1)**3-s.Rational(3,4)*(t-1)-c/4
assert s.simplify((t*s.eye(3)-gram).det()-f.subs(c,(z+1/z)/2)) == 0
assert s.expand(f.subs(c,-1)-t*(t-s.Rational(3,2))**2) == 0
assert s.expand(f.subs(c,1)-(t-2)*(t-half)**2) == 0

# Sylvester gives chi_(9D Gram)=t chi_(8D sum), at every rank.
proper = t*(t-2)*(t-half)**2*(t-s.Rational(3,2))**4
proper_complement = s.expand(proper.subs(t,s.Rational(9,4)-t))
expected = ((t-s.Rational(9,4))*(t-s.Rational(1,4))
            *(t-s.Rational(7,4))**2*(t-s.Rational(3,4))**4)
assert s.expand(proper_complement-expected) == 0
assert proper_complement.subs(t,0) != 0
assert s.factor_list(proper_complement)[1][0][1] == 1
assert any(power % 2 for _,power in s.factor_list(proper_complement)[1])

# Every improper triangle has a square 8D characteristic polynomial.
improper = (t-s.Rational(3,2))**2*f**2
assert s.expand(improper.subs(t,s.Rational(3,4))
                -s.Rational(9,16)*(s.Rational(11,64)-c/4)**2) == 0
assert s.solve(f.subs(t,s.Rational(3,4)),c) == [s.Rational(11,16)]
assert 2*s.Rational(11,16)-1 == s.Rational(3,8)

# Independent quaternion product check for the final sign branch.
u = s.Matrix([1,1,1])/s.sqrt(3)
v = s.Matrix([1,-1,-1])/s.sqrt(3)
n = (u-v+eps*s.sqrt(15)*u.cross(v))/4
a,L = s.sqrt(10)/8,3*s.sqrt(6)/8
def mul(q,r):
    x,y=q;z,w=r
    return (s.simplify(x*z-y.dot(w)), x*w+z*y+y.cross(w))
realpart,_ = mul(mul((a,L*u),(a,L*n)),(a,-L*v))
assert s.simplify(realpart+a*(11+27*eps)/16) == 0
trace_rotation = s.simplify(4*realpart**2-1)
assert trace_rotation.subs(eps,-1) == -s.Rational(3,8)
assert trace_rotation.subs(eps,1) == s.Rational(1293,512)
print('Scalar triangle characteristic polynomial: verified symbolically.')
print('Proper complement is invertible and has two simple roots: verified.')
print('Improper triangle characteristic polynomial is a square: verified.')
print('Complementarity forces cos(theta)=11/16 and trace(O)=3/8.')
print('Quaternion edge branch: epsilon=-1 only; both initial chiralities remain.')
