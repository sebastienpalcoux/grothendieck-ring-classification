"""Individual cubic-label projectors across all five absorption charges.

All last-pair label projectors commute with the first-strand absorption
D1.  They are therefore one common family in the five-charge Weil gauge.
This file computes the five small-constituent projections in their common
cubic eigenspace.  Numeric reconnaissance only; no failure is a proof.
"""
import numpy as np
from scipy.linalg import block_diag

q=np.exp(2j*np.pi/5);z=np.exp(2j*np.pi/30);omega=z**10
sqrt5=np.sqrt(5);phi=(1+sqrt5)/2
exps=(-3,3,-10,10)


def orth(X,tol=1e-9):
    U,s,_=np.linalg.svd(X,full_matrices=False)
    return U[:,s>tol]


def spectral(A,a):
    P=np.eye(len(A),dtype=complex)
    for b in exps:
        if a!=b:P=P@(A-z**b*np.eye(len(A)))/(z**a-z**b)
    return (P+P.conj().T)/2


def make(kappa,root):
    X=(-sqrt5*kappa*(phi-1+kappa)-1+q**-2)/(q**2-q**-2)
    Y=-1-X
    u=(X+root*np.sqrt(X*X-4+0j))/2
    Q=(q-q**-1)*(kappa**-1-kappa)
    v=(Y+Q/(2*u-X))/2
    phases=np.array([1,u,v,1/v,1/u])
    H=np.array([[phases[j] if (i+j)%5==0 else 0 for j in range(5)]for i in range(5)])
    F=np.array([[-q**(2*i*i-i*j)/sqrt5 for j in range(5)]for i in range(5)])
    T=F*kappa;C=H@np.linalg.matrix_power(T,2)
    assert np.linalg.norm(C.conj().T@C-np.eye(5))<1e-12
    Ac=[];small=[]
    for k in range(5):
        Jk=np.diag(q**(-k*np.arange(5)))
        Tk=q**(-3*k*k)*T@Jk
        A=Tk@C.conj().T
        Ac.append(A)
        seed=spectral(C,-3 if k in (0,1,4) else 3)
        L=orth(seed)
        for _ in range(5):L=orth(np.column_stack([L,A@L,C@L]))
        assert L.shape[1]==(4 if k==0 else 3)
        small.append(np.eye(5)-L@L.conj().T)
    return C,Ac,small


def common(family=-10):
    blocks=[]
    for kappa in (omega**2,omega):
        for root in (1,-1):
            C,As,small=make(kappa,root)
            E=orth(spectral(C,family))
            Qs=[E.conj().T@P@E for P in small]
            blocks.append(dict(kappa=kappa,root=root,E=E,Qs=Qs,C=C,As=As))
    qs=[block_diag(*[np.kron(b['Qs'][k],np.eye(2))for b in blocks])for k in range(5)]
    for a in qs:
        assert np.linalg.norm(a@a-a)<1e-12 and abs(np.trace(a)-4)<1e-12
    return blocks,qs


if __name__=='__main__':
    b,qs=common()
    print('Five4D constituent projections in common12D cubic eigenspace.')
    print('Trace Gram',np.round([[np.trace(a@c).real for c in qs]for a in qs],9))
    print('Sum eigenvalues',np.linalg.eigvalsh(sum(qs)))
    M=np.array([a.ravel()for a in qs]);print('Linear span rank',np.linalg.matrix_rank(M,tol=1e-9))
    pauli=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    for i,a in enumerate(b):
        print('Type',i,'c eigen multiplicity',len(a['Qs'][0]))
        if len(a['Qs'][0])==2:
            print(np.round([[np.trace(p@s).real/2 for s in pauli]for p in a['Qs']],8))
    # Charge-zero pivotal form, transported to the common C-eigenspace.
    J2=np.array([[0,1],[-1,0]],complex)
    S=np.array([[q**(-2*i*i) if (i+j)%5==0 else 0 for j in range(5)]for i in range(5)])
    forms=[]
    for a in b:
        H=a['C']@a['As'][0]@a['C']
        forms.append(np.kron(a['E'].T@S@H@a['E'],J2))
    Omega=block_diag(*forms)
    for k in range(5):
        assert np.linalg.norm(qs[k].T@Omega-Omega@qs[-k%5])<1e-12
    np.savez(__file__.replace('.py','.npz'),Qs=np.array(qs),Omega=Omega,
             Cs=np.array([a['C']for a in b]),As=np.array([a['As']for a in b]),
             E0=b[0]['E'],E1=b[1]['E'],E2=b[2]['E'],E3=b[3]['E'])
