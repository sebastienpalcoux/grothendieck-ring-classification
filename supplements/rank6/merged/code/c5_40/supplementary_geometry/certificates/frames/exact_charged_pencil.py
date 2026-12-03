"""Exact certificate for the shared rank4 charged projector pencil.

Within each rich scalar type the cubic eigenspace has dimension2.
The two roots give opposite orientations of the same qubit projector
pencil.  The five small-channel projections have one latitude +1/sqrt5
and four latitudes -1/sqrt5.  Consequently they admit the common
quaternionic Fourier3 fine-channel construction.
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
sqrt5=q+q**-1-q**2-q**-2;phi=(K.one+sqrt5)/2


def make_matrix(field,f,n=5):
    return DomainMatrix.from_list_flat([f(i,j)for i in range(n)for j in range(n)],(n,n),field)


def trace(A):
    return sum((A.rep.getitem(i,i)for i in range(A.shape[0])),A.domain.zero)


def equal(A,B):return (A-B).is_zero_matrix


def solve(A,b,field):
    M=[list(row)+[v]for row,v in zip(A,b)];r=0;piv=[]
    for j in range(len(A[0])):
        k=next((k for k in range(r,len(M))if M[k][j]),None)
        if k is None:continue
        M[k],M[r]=M[r],M[k];t=M[r][j];M[r]=[a/t for a in M[r]]
        for k in range(len(M)):
            if k!=r and M[k][j]:
                t=M[k][j];M[k]=[a-t*b for a,b in zip(M[k],M[r])]
        piv.append(j);r+=1
    assert all(any(row[:-1])or not row[-1]for row in M)
    assert len(piv)==len(A[0])
    return [M[i][-1]for i in range(len(piv))]


for kappa,c in ((omega**2,-10),(omega,10)):
    print('Building exact charged pencil',c,flush=True)
    X=(-sqrt5*kappa*(phi-K.one+kappa)-K.one+q**-2)/(q**2-q**-2)
    Y=-K.one-X
    u_symbol=sp.Symbol('u')
    E=MonogenicFiniteExtension(sp.Poly.from_list([K.one,-X,K.one],gens=u_symbol,domain=K))
    lift=lambda a:E.convert(a,K)
    u=E.generator
    v=(lift(Y)+lift((q-q**-1)*(kappa**-1-kappa))/(2*u-lift(X)))/2
    phases=[E.one,u,v,E.one/v,E.one/u]
    H=make_matrix(E,lambda i,j:phases[j]if(i+j)%5==0 else E.zero)
    F=make_matrix(E,lambda i,j:lift(-q**((2*i*i-i*j)%5)/sqrt5))
    T=F*lift(kappa);C=H*T**2
    I=make_matrix(E,lambda i,j:E.one if i==j else E.zero)
    diagonal=lambda k:make_matrix(E,lambda i,j:lift(q**((k*i)%5))if i==j else E.zero)
    Pc=I
    for a in (-3,3,-10,10):
        if a!=c:Pc=(Pc*(C-I*lift(z**a)))*lift(K.one/(z**c-z**a))
    assert equal(Pc*Pc,Pc)and trace(Pc)==E(2)
    Qs=[]
    for k in range(5):
        print('  charge',k,flush=True)
        out=1 if k==0 else 2 if k in(1,4) else 3
        blocks=[(m,L)for m,L in data['channels'][out]if c in L]
        av=[data['overlaps'](blocks[0][1],-1 if out==1 else 1)[c,a]
            for a in data['all_exponents']]
        bv=[data['overlaps'](blocks[1][1],-1 if out==1 else 1)[c,a]
            for a in data['all_exponents']]
        alpha=z**(2*c)*sum((z**a*b for a,b in zip(data['all_exponents'],av)),K.zero)
        beta=z**(2*c)*sum((z**a*b for a,b in zip(data['all_exponents'],bv)),K.zero)
        hk=(H*diagonal(-k))*lift(q**((-3*k*k)%5))
        Q=((Pc*hk*Pc)-Pc*lift(alpha))*lift(K.one/(beta-alpha))
        assert equal(Q*Q,Q)and trace(Q)==E.one
        Qs.append(Q)
    # The same trace-zero involution gives the two opposite latitudes.
    basis=[Pc,Qs[0],Qs[1],Qs[2]]
    gram=[[trace(a*b)for b in basis]for a in basis]
    targets=[E.zero,lift(K.one/sqrt5),lift(-K.one/sqrt5),lift(-K.one/sqrt5)]
    coeff=solve(gram,targets,E)
    Z=sum((a*t for a,t in zip(basis,coeff)),Pc*E.zero)
    assert equal(Z*Z,Pc)and trace(Z)==E.zero
    for k,Q in enumerate(Qs):
        sign=1 if k==0 else -1
        assert trace(Z*Q)==lift(K(sign)/sqrt5)
        # The off-latitude part anticommutes with Z and squares toPc/5.
        off=Q-(Pc+Z*lift(K(sign)/sqrt5))*lift(K.one/2)
        assert equal(Z*off+off*Z,Pc*E.zero)
        assert equal(off*off,Pc*lift(K.one/5))
    x1=E(5)*trace(Qs[0]*Qs[1])/2-E.one
    x2=E(5)*trace(Qs[0]*Qs[2])/2-E.one
    assert x1+x2==lift(K.one/2)
    assert (2*(x2-x1))**2==lift(K(15)-6*sqrt5)
    # The root involution u -> u^{-1} fixes the trace Gram and reverses
    # triple traces: it is the transpose orientation on the rank2 corners.
    def inverse_root(a):
        ans=E.zero
        for coeff in a.rep.to_list():ans=ans/u+lift(coeff)
        return ans
    print('  checking trace orientation',flush=True)
    for a in Qs:
        for b in Qs:
            assert inverse_root(trace(a*b))==trace(a*b)
    # The trace Gram fixes the orthogonal map on the3D traceless corner.
    # One nonzero alternating triple fixes its orientation.
    a,b,cc=Qs[:3]
    triple=trace(a*b*cc)
    reverse=trace(cc*b*a)
    assert triple!=reverse and inverse_root(triple)==reverse
    # Noncommutativity ensures this identifies the full matrix algebraM2.
    assert not equal(Qs[0]*Qs[1],Qs[1]*Qs[0])
    print('Exact family',c,': rank2 pencil, latitude±1/sqrt5, opposite root orientation verified.')

print('The quaternionic Fourier3 model therefore realizes all five shared-frame conditions.')
print('This certificate does not assert compatibility between the two cubic families.')
