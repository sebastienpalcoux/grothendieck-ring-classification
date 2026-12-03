"""Certify unitary feasibility for every real root on the punctured tori.

Floating point supplies trial frames only. Every accepted frame is checked using
integer arithmetic against the rational Horn-polytope tolerance from the proof.
"""
from functools import cache
from fractions import Fraction
from math import factorial
import numpy as np
from scipy.linalg import schur
from scipy.optimize import linear_sum_assignment
from r10_near_torus_rigidity import data, tw

L = 10**12

def arctan_inv(q):
    return sum(Fraction((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(16))

# Machin's formula; the alternating-series tail is at most the next term.
pi0 = 16*arctan_inv(5)-4*arctan_inv(239)
assert Fraction(16,33*5**33)+Fraction(4,33*239**33)<Fraction(1,10**20)

@cache
def rational_phase(k):
    quadrant,reduced=divmod(k%360+45,90)
    y=pi0*(reduced-45)/180
    assert abs(y)<1 and Fraction(1,factorial(26))<Fraction(1,10**25)
    a=sum((-1)**j*y**(2*j)/factorial(2*j) for j in range(14))
    b=sum((-1)**j*y**(2*j+1)/factorial(2*j+1) for j in range(14))
    for i in range(quadrant%4):a,b=-b,a
    # Each component differs from the exact root by at most 2/L.
    return round(L*a),round(L*b)

def rounded(matrix):
    return (np.rint(L*matrix.real).astype(np.int64).astype(object),
            np.rint(L*matrix.imag).astype(np.int64).astype(object))

def starred(a):return a[0].T,-a[1].T

def times(a,b):return a[0]@b[0]-a[1]@b[1],a[1]@b[0]+a[0]@b[1]

def gram(a):return times(starred(a),a)

def close_to_zero(a,den):
    # Bound spectral norm by dimension times the largest absolute entry.
    assert max(a[0].shape)*np.max(abs(a[0])+abs(a[1]))*10**8<den

def check_frames(v,w,b,c):
    n=len(w);k=v.shape[1];iv=np.eye(k,dtype=object);iw=np.eye(n,dtype=object)
    V=rounded(v);W=rounded(w)
    for X,I in [(V,iv),(W,iw)]:
        gr,gi=gram(X);close_to_zero((gr-L**2*I,gi),L**2)
    hr,hi=times(V,starred(V));H=(2*hr-L**2*iw,2*hi)
    def diag(exps):
        b=[rational_phase(int(k)) for k in exps]
        return tuple(np.diag(np.array([t[j] for t in b],dtype=object)) for j in (0,1))
    T=times(times(H,diag(b)),W);C=times(W,diag(c))
    close_to_zero((T[0]-L**2*C[0],T[1]-L**2*C[1]),L**4)

def find_frames(a,b,c):
    n=len(a);sg=a[0];positive=sum(x==sg for x in a)
    c=np.array([(-i-sg)%360 for i in c]);b=np.array(b)
    ph=lambda s:np.exp(s*(2j*np.pi/360))
    bv,cv=ph(b),ph(c)
    rng=np.random.default_rng(188)
    u,_,_=np.linalg.svd(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))
    current=(u*cv)@u.conj().T
    for step in range(1500):
        corr=current*bv.conj()[None,:]
        _,u=np.linalg.eigh((corr+corr.conj().T)/2)
        V=u[:,-positive:];H=2*V@V.conj().T-np.eye(n)
        e,W=schur(H*bv,output='complex');e=np.diag(e)
        match=linear_sum_assignment(abs(e[:,None]-cv[None,:])**2)[1]
        if max(abs(e-cv[match]))<1e-11:
            check_frames(V,W,b,c[match]);return
        current=(W*cv[match])@W.conj().T
    raise ArithmeticError('No rational witness was produced for this triple')

def verify():
    checked=0
    for (z,sg),blocks in data.items():
        exps=[0,6,10,15,20,24] if (z,sg)!=(1,0) else [0,6,15,24]
        local=[[90*sg,180+90*sg],[(-60*(sg+2*i))%360 for i in range(3)],[(tw[z]-12*e)%360 for e in exps]]
        for mult,raw in blocks:
            m=tuple(map(int,raw));cc=[m[:2],m[2:5],m[5:]]
            if sum(cc[0])==1:continue
            args=[[k for k,length in zip(vals,counts) for _ in range(length)] for vals,counts in zip(local,cc)]
            find_frames(*args);checked+=1
    print(f'Certified rational unitary approximations for all {checked} non-character entries of the finite and affine tables.')
if __name__=='__main__':verify()
