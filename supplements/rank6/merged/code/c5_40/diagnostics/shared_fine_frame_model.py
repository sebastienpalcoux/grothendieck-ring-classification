"""Match the explicit Fourier3 quaternionic frame to all five actual charges.

This is a numerical local construction, using the already exact scalar
Weil models.  It does not solve mixed c/e caps or any remaining pentagon.
"""
import numpy as np
from scipy.linalg import block_diag
from charged_frames import common,q
from quaternionic_three_by_three import model,pencil


def make(family):
    blocks,Qs=common(family)
    S=np.array([[q**(-2*i*i) if(i+j)%5==0 else 0 for j in range(5)]for i in range(5)])
    forms=[];changes=[];local=[]
    rich=[];poor=[];offset=0
    for t,b in enumerate(blocks):
        H=b['C']@b['As'][0]@b['C']
        B=b['E'].T@S@H@b['E'];n=len(B)
        assert np.linalg.norm(B-np.diag(np.diag(B)))<1e-12
        D=np.diag(np.exp(-.5j*np.angle(np.diag(B))))
        PP=[D.conj().T@P@D for P in b['Qs']]
        if n==2:
            if PP[0][0,1].real<0:
                D=D@np.diag([1,-1]);PP=[D.conj().T@P@D for P in b['Qs']]
            rich.append((offset,PP))
        else:poor.append(offset)
        changes.append(np.kron(D,np.eye(2)))
        forms.append(np.kron(B,np.array([[0,1],[-1,0]])))
        offset+=2*n
    assert len(rich)==len(poor)==2
    P0=rich[0][1];P1=rich[1][1]
    assert max(np.linalg.norm(a.conj()-b)for a,b in zip(P0,P1))<1e-12
    # If the first scalar plane's z-coordinate has the opposite convention,
    # swap both local scalar coordinates, preserving the conjugate matching.
    swap=P0[0][0,0].real<.5
    r0=rich[0][0];r1=rich[1][0]
    a,b=(2,0) if swap else (0,2)
    order=[r0+a,r0+a+1,r1+b,r1+b+1,poor[0],poor[0]+1,
           r0+b,r0+b+1,r1+a,r1+a+1,poor[1],poor[1]+1]
    perm=np.eye(12)[:,order]
    change=block_diag(*changes)@perm
    canonical=[change.conj().T@Q@change for Q in Qs]
    phases=[np.sqrt(5)*Q[0,6]for Q in canonical]
    for k,(Q,phase) in enumerate(zip(canonical,phases)):
        assert abs(abs(phase)-1)<1e-12
        assert np.linalg.norm(Q-pencil(1 if k==0 else -1,phase))<1e-12
    W,pp=model();P=[change@p@change.conj().T for p in pp]
    Omega=block_diag(*forms)
    assert max(np.linalg.norm(p.T@Omega-Omega@p)for p in P)<1e-12
    error=0
    for Q in Qs:
        for i,p in enumerate(P):
            error=max(error,np.linalg.norm(p@Q@p-p/3))
            for j,r in enumerate(P):
                if i!=j:error=max(error,np.linalg.norm(p@Q@r@Q@p-2*p/45))
    assert error<1e-12
    return dict(Qs=Qs,P=P,Omega=Omega,change=change,phases=phases,error=error)


if __name__=='__main__':
    for family in (-10,10):
        ans=make(family)
        print('Family',family,'maximum common-frame error',ans['error'],
              'phase angles /pi',np.angle(ans['phases'])/np.pi)
        np.savez(__file__.replace('.py',f'_{family}.npz'),**ans)
