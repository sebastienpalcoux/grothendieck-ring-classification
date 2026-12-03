"""Relative induction and exact center restrictions for the adjoint-E6 extension."""
from collections import Counter
from itertools import product
from math import isqrt
from pathlib import Path
import sys
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "classification"))
from verify_ising_boundary import *

# HRW's S numerator and its vacuum row in F_p, p=1 mod 48.
def evaluate(array, h=1):
    return (array @ np.array([pow(u,h*j,prime) for j in range(16)],dtype="int64")) % prime

def inv(x):
    return pow(int(x)%prime,-1,prime)

def inverses(row):
    return np.array([inv(v) for v in row],dtype="int64")

def divide(a,b):
    return a*inv(b)%prime

unit=np.eye(10,dtype="int64")
D0=evaluate(Dhalf); dh=evaluate(hs[0]); hs0=evaluate(hs); chi=hs0*inverses(dh)%prime
Hd=hs0*inv(D0)%prime
dualh=np.array([0,1,2,4,3,5,6,7,8,9])
Vh=Hd[dualh]*inverses(Hd[0])%prime
NB=((Hd[:,None,:]*Hd[None,:,:]%prime)@Vh.T)%prime
assert np.array_equal(NB[0],unit) and NB.max()<=4
dy=(2*one+s2+s3+mul(s2,s3))
dr=one+s3
base_dims=np.array([one,one,dr,dy,dy,mul(dr,dy)])
Dinvvec=6*one-2*s3-mul(s2,s3)
assert np.array_equal(mul(Dinvvec,Ds),48*one)
G=sum(m@m.T for m in Falt)
GG=sp.Matrix(G)
detG=int(GG.det())
adj=np.array(GG.adjugate(),dtype="int64")
dims_mod=evaluate(base_dims)
def lifts(vec,k=0):
    if k==10:
        if not any(vec):yield ()
        return
    v=hbranch[:,k]
    bound=min(int(c//n) for c,n in zip(vec,v) if n)
    for a in range(bound+1):
        for tail in lifts(vec-a*v,k+1):
            yield (a,)+tail

def admissible_cols():
    cols=[]
    for v in product(*(range(1+isqrt(int(a))) for a in G.diagonal())):
        x=np.array(v,dtype="int64")
        n0,ng,nr,ny,ngy,nry=v
        if n0>1 or n0+ng+nr==0 or x@adj@x>detG:continue
        q2=nry-ny-ngy-nr
        q3=-n0-ng+2*nr
        q6=-n0-ng-nr+2*ny+2*ngy-nry
        if q2 and (n0 or ng or q3 or q6):continue
        low=[]
        for b in range(10):
            if (n0 and hphase[b]!=0) or (ng and hphase[b] not in (0,24)):continue
            if (q3 and hphase[b]%4) or (q6 and hphase[b]%2):continue
            remainder=x[:3]-hbranch[:,b]
            if min(remainder)<0:continue
            if any(all(not c or hphase[b]==hphase[i] for i,c in enumerate(m)) for m in lifts(remainder)):
                low.append(b)
        if low:
            cols.append((v,int(x@dims_mod*inv(evaluate(Ds))%prime),tuple(low)))
    return cols

def coefficient_candidates(cols):
    passing=[]
    for P in lifts(np.array([1,1,2])):
        if P[3]!=P[4]:continue
        z=np.array(P)@chi%prime
        wlist=[];qs=[];choices=[]
        for b,zz in enumerate(z):
            disc=(int(zz)**2+4)%prime
            assert disc
            roots2=sp.sqrt_mod(disc,prime,all_roots=True)
            if len(roots2)!=2:break
            w=np.array([divide(int(zz)+int(sq),2) for sq in roots2])
            # The true roots and all integers have images at our split prime.
            assert all((w*w-zz*w-1)%prime==0) and all((1+w*w)%prime!=0)
            q=np.array([divide(dh[b],D0)*inv(1+t*t)%prime for t in w])
            oo=[{v for v,qc,bs in cols if qc==thisq and b in bs} for thisq in q]
            if not all(oo):break
            wlist.append(w);qs.append(q);choices.append(oo)
        if len(choices)==10:
            passing.append((P,np.array(wlist),np.array(qs),choices))
    return passing

def frames(P,w,q,oo):
    NP=np.einsum('i,ijk->jk',P,NB)
    cs={}
    # Each low label has precisely one neutral decoration.
    for b,L in enumerate(oo):
        assert all(np.array_equal(x[:3],hbranch[:,b]) for xs in L for x in xs)
        cs[b]=[]
        for v in sorted(L[0]):
            for m1t in lifts(np.array(v[3:])):
                m1=np.array(m1t);m2=NP[b]-m1
                if min(m2)<0 or tuple(hbranch[:,b])+tuple(hbranch@m2) not in L[1]:continue
                vs=np.array([q*((chi[b][:,None]+w*(m@chi %prime)[:,None])%prime)%prime for m in (m1,m2)]).transpose(1,2,0)
                if vs[b,0,1]==vs[b,1,0]:
                    cs[b].append((m1,vs))
    order=sorted(cs,key=lambda b:len(cs[b]))
    def rec(i,chosen):
        if i==10:
            yield np.array([cs[b][chosen[b]][0] for b in range(10)]).T
            return
        b=order[i]
        for k,(m,Sb) in enumerate(cs[b]):
            if all(np.array_equal(Sb[a],cs[a][j][1][b].T) for a,j in chosen.items()):
                chosen[b]=k
                yield from rec(i+1,chosen)
                del chosen[b]
    return NP,list(rec(0,{}))
if __name__=='__main__':
    cols=admissible_cols()
    coeffs=coefficient_candidates(cols)
    for P,w,q,choices in coeffs:
        lift=(0,1,0,0,0,0)
        hits=[(b,j,ss) for b,ll in enumerate(choices) for j,ss in enumerate(ll) if lift in ss]
        assert len(hits)==1 and hits[0][0]==1 and hits[0][2]=={lift}
    print('allowed P:',[tuple(i for i,x in enumerate(P) if x) for P,*rest in coeffs])
    counts=[]
    for P,w,q,oo in coeffs:
        NP,Fms=frames(P,w,q,oo)
        print('P, frames',P,len(Fms))
        counts.append((tuple(i for i,x in enumerate(P) if x),len(Fms)))
    assert counts==[((7,8),0),((2,9),4)]
