"""Exact nonzero certificate for the mixed-frame endpoint reduction.

The coefficient of sin(2 theta_c) in each partition-weighted mixed cap
equation is the entry of L_k J_c L_k* + lambda L_0 J_c L_0*.
We certify the squared coefficient of the COMPLETE summed operator
K=sum_{k=1}^4 L_k J_c L_k* + 4 lambda L_0 J_c L_0* without choosing
any eigenvectors or square roots:

    |h_1+h_2+h_3+h_4|^2 = (9+4 sqrt(5))/9.

This strictly positive value is sufficient for the quaternionic
sum-of-squares argument to force the endpoint angles.
"""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
import sympy as sp
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from sympy.polys.matrices import DomainMatrix

ROOT=Path(__file__).resolve().parent
source=ROOT/'verify_near_three_channels.py'
data={'__file__':str(source)}
with redirect_stdout(StringIO()):exec(source.read_text(),data)
K=data['field'];z=K.unit;q=z**6;omega=z**10
sqrt5=q+q**-1-q**2-q**-2;phi=(K.one+sqrt5)/2;kappa=omega
X=(-sqrt5*kappa*(phi-K.one+kappa)-K.one+q**-2)/(q**2-q**-2)
Y=-K.one-X
E=MonogenicFiniteExtension(sp.Poly.from_list([K.one,-X,K.one],gens=sp.Symbol('u'),domain=K))
lift=lambda a:E.convert(a,K)
u=E.generator
v=(lift(Y)+lift((q-q**-1)*(kappa**-1-kappa))/(2*u-lift(X)))/2
phases=[E.one,u,v,E.one/v,E.one/u]


def mat(f):
    return DomainMatrix.from_list_flat([f(i,j)for i in range(5)for j in range(5)],(5,5),E)


def trace(A):return sum((A.rep.getitem(i,i)for i in range(5)),E.zero)
def eq(A,B):return(A-B).is_zero_matrix
def root_swap(a):
    ans=E.zero
    for coeff in a.rep.to_list():ans=ans/u+lift(coeff)
    return ans


def solve(A,b):
    M=[list(row)+[a]for row,a in zip(A,b)]
    for j in range(len(A)):
        k=next(k for k in range(j,len(A))if M[k][j])
        M[k],M[j]=M[j],M[k];c=M[j][j];M[j]=[a/c for a in M[j]]
        for k in range(len(A)):
            if k!=j and M[k][j]:
                c=M[k][j];M[k]=[a-c*b for a,b in zip(M[k],M[j])]
    return[row[-1]for row in M]


I=mat(lambda i,j:E.one if i==j else E.zero)
H=mat(lambda i,j:phases[j]if(i+j)%5==0 else E.zero)
F=mat(lambda i,j:lift(-q**((2*i*i-i*j)%5)/sqrt5))
C=H*(F*lift(kappa))**2
def diagonal(k):return mat(lambda i,j:lift(q**((k*i)%5))if i==j else E.zero)
def spectral(a):
    P=I
    for b in(-3,3,-10,10):
        if a!=b:P=(P*(C-I*lift(z**b)))*lift(K.one/(z**a-z**b))
    return P
Pc,Pe=spectral(-10),spectral(10)
assert eq(Pc*Pc,Pc)and trace(Pc)==E.one
assert eq(Pe*Pe,Pe)and trace(Pe)==E(2)
assert eq(H*H,I)
hs=[(H*diagonal(-k))*lift(q**((-3*k*k)%5))for k in range(5)]
hinv=[(diagonal(k)*H)*lift(q**((3*k*k)%5))for k in range(5)]
assert all(eq(a*b,I)for a,b in zip(hs,hinv))
# The charge-zero pivotal antiunitary pairs opposite charges.  Since the
# scalar models are unitary, conjugation of h_k equals (h_k^{-1})^T.
# In the canonical pivotal bases this becomes L_{-k}=q^{-k^2} conjugate(L_k),
# so the paired-charge sum of the Hermitian bridge contractions is real.
Omega=mat(lambda i,j:lift(q**((-2*i*i)%5))*phases[i]if i==j else E.zero)
Omega_inv=mat(lambda i,j:E.one/(lift(q**((-2*i*i)%5))*phases[i])if i==j else E.zero)
assert eq(C.transpose()*Omega,Omega*C)
for k in range(5):
    assert eq(Omega_inv*hinv[k].transpose()*Omega,hs[-k%5]*lift(q**((k*k)%5)))
Qs=[]
for k,h in enumerate(hs):
    out=1 if k==0 else 2 if k in(1,4)else 3
    blocks=[(m,L)for m,L in data['channels'][out]if 10 in L]
    values=[]
    for _,L in blocks[:2]:
        ov=data['overlaps'](L,-1 if out==1 else 1)
        values.append(z**20*sum((z**a*ov[10,a]for a in data['all_exponents']),K.zero))
    alpha,beta=values
    Q=(Pe*h*Pe-Pe*lift(alpha))*lift(K.one/(beta-alpha))
    assert eq(Q*Q,Q)and trace(Q)==E.one
    Qs.append(Q)
basis=[Pe,*Qs[:3]]
gram=[[trace(a*b)for b in basis]for a in basis]
coeff=solve(gram,[E.zero,lift(K.one/sqrt5),lift(-K.one/sqrt5),lift(-K.one/sqrt5)])
Z=sum((a*c for a,c in zip(basis,coeff)),Pe*E.zero)
assert eq(Z*Z,Pe)and trace(Z)==E.zero
Rp,Rm=(Pe+Z)*lift(K.one/2),(Pe-Z)*lift(K.one/2)
assert eq(Rp*Rp,Rp)and eq(Rm*Rm,Rm)
print('Exact rich/poor spectral projections and canonical latitude involution verified.',flush=True)

# The scalar inner products of normalized bridge columns are computed by
# rank-one traces.  The root swap supplies the second rich scalar type.
rho=[trace(Pc*hi*Pe*h)for h,hi in zip(hs,hinv)]
assert all(root_swap(a)==a and a for a in rho)
assert all(rho[k]==rho[-k%5]for k in range(5))
lam=(K.one+sqrt5)/6
weights=[lift(4*lam)/rho[0]]+[E.one/a for a in rho[1:]]
npair=[[trace(Pc*hinv[k]*Rp*hs[l])for l in range(5)]for k in range(5)]
mpair=[[trace(Pc*hinv[k]*Rm*hs[l])for l in range(5)]for k in range(5)]
norm=sum((weights[k]*weights[l]*npair[k][l]*root_swap(mpair[l][k])
          for k in range(5)for l in range(5)),E.zero)
target=lift((K(9)+4*sqrt5)/9)
assert norm==target
print('Squared coefficient of the complete partition-weighted sum K = (9+4 sqrt(5))/9 > 0.',flush=True)
print('The exact mixed-cap sum of squares therefore forces sin(2 theta_c)=0.',flush=True)
