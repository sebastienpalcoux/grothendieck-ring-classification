"""Explicit six common fine-channel projectors for a charged frame pencil.

Three orthogonal quaternionic lines lie in each of two H^3 sectors.
The two bases use the Fourier3 matrix in one complex subfield, with one
row of the second basis multiplied by the perpendicular quaternion j.
Every member of the rank4 projector pencil below has scalar compression
1/3 and pairwise isoclinic cross coefficient2/45 on these six lines.
This constructs this local shared-frame subsystem, not an associator.
"""
import numpy as np
from scipy.linalg import block_diag


def quaternion(a,b=0):
    return np.array([[a,b],[-np.conjugate(b),np.conjugate(a)]],complex)


def model():
    omega=np.exp(2j*np.pi/3)
    F=np.block([[quaternion(omega**(i*j))/np.sqrt(3) for j in range(3)]for i in range(3)])
    D=block_diag(np.eye(2),quaternion(0,1),np.eye(2))
    W=block_diag(F,D@F)
    assert np.linalg.norm(W.conj().T@W-np.eye(12))<1e-12
    p=[W[:,2*i:2*i+2]@W[:,2*i:2*i+2].conj().T for i in range(6)]
    return W,p


def pencil(sign,phase):
    I4=np.eye(4);Z=np.diag([1,1,-1,-1]);Q=np.zeros((12,12),complex)
    plus=np.arange(4);minus=np.arange(6,10)
    Q[np.ix_(plus,plus)]=(I4+sign*Z/np.sqrt(5))/2
    Q[np.ix_(minus,minus)]=(I4-sign*Z/np.sqrt(5))/2
    Q[np.ix_(plus,minus)]=phase*I4/np.sqrt(5)
    Q[np.ix_(minus,plus)]=np.conjugate(phase)*I4/np.sqrt(5)
    return Q


if __name__=='__main__':
    W,ps=model()
    for sign in (1,-1):
        for phase in (1,-1,1j,np.exp(.237j),np.exp(1.173j)):
            Q=pencil(sign,phase)
            assert np.linalg.norm(Q@Q-Q)<1e-12
            for i,p in enumerate(ps):
                assert np.linalg.norm(p@Q@p-p/3)<1e-12
                for j,r in enumerate(ps):
                    if i!=j:
                        assert np.linalg.norm(p@Q@r@Q@p-2*p/45)<1e-12
    print('All shared scalar compressions and isoclinic cross operators verified.')
    print('The formulas work for either sign and every scalar phase of modulus1.')
