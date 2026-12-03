"""A unitary solution of the three-strand C5 absorption relations at level forty."""
import sympy as sp
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from sympy.polys.matrices import DomainMatrix

K = sp.QQ.cyclotomic_field(30)
z = K.unit
q, omega = z**6, z**10
sqrt5 = q + q**-1 - q**2 - q**-2
phi = (K.one + sqrt5)/K(2)
h = sp.Symbol("h")

def matrix(size, field, f):
    return DomainMatrix.from_list_flat([f(i,j) for i in range(size) for j in range(size)], (size,size),field)

for kappa in (omega**2, omega):
    X = (-sqrt5*kappa*(phi-K.one+kappa)-K.one+q**-2)/(q**2-q**-2)
    Y = -K.one-X
    assert X*Y == 3*(phi-K.one)-K(2)
    E = MonogenicFiniteExtension(sp.Poly.from_list([K.one,-X,K.one], gens=h, domain=K))
    def lift(value): return E.convert(value,K)
    u = E.generator
    Q = (q-q**-1)*(kappa**-1-kappa)
    v = (lift(Y)+lift(Q)/(2*u-lift(X)))/2
    assert v**2-lift(Y)*v+E.one == E.zero
    phases = [E.one, u, v, E.one/v, E.one/u]
    H = matrix(5,E,lambda i,j: phases[j] if (i+j)%5 == 0 else E.zero)
    fourier = matrix(5,E,lambda i,j: lift(-q**((2*i*i-i*j)%5)/sqrt5))
    T = fourier*lift(kappa)
    C = H*T**2
    Ci = T*H
    def diagonal(shift):
        return matrix(5,E,lambda i,j: lift(q**((i*shift)%5)) if i==j else E.zero)
    eye = diagonal(0)
    def equal(x,y): return (x-y).is_zero_matrix
    assert equal(T**3,eye)
    assert equal(H**2,eye)
    eig = [z**(-3), z**3, omega**2, omega, kappa]
    # The characteristic polynomial of unitary C is determined by det C, tr C, tr C².
    # The diagonal of the square uses only 25 products.
    trace = lambda mat: sum((mat.rep.getitem(i,i) for i in range(5)),E.zero)
    assert trace(C) == lift(sum(eig,K.zero))
    assert sum((C.rep.getitem(i,j)*C.rep.getitem(j,i) for i in range(5) for j in range(5)),E.zero) == lift(sum((e*e for e in eig),K.zero))
    assert T.det() == lift(kappa**5) and sp.prod(phases) == E.one
    assert lift(sp.prod(eig)) * T.det() == E.one
    W=diagonal(1)*lift(q**3)
    V=C*W*Ci
    assert equal(W*V, (V*W)*lift(q))
    assert equal(V**5,eye)
    As=[]
    for k in range(5):
        Hk=(H*diagonal(-k))*lift(q**((-3*k*k)%5))
        Tk=(T*diagonal(-k))*lift(q**((-3*k*k)%5))
        assert equal(Hk**2,eye*lift(q**((-k*k)%5)))
        assert equal(Tk**3,Hk**2)
        As.append(Tk*Ci)
    for k,A in enumerate(As):
        next_A=As[(k+1)%5]
        assert equal((next_A*V)*lift(q**k),A)
        assert equal(next_A*W,W*A)
    print(f"Verified all five charges for kappa = omega^{2 if kappa==omega**2 else 1}.",flush=True)
