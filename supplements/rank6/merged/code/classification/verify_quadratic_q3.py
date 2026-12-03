"""Exclude the (3,4,4,12) frame at every quadratic conductor and height."""
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import sys
import numpy as np

folder = Path(__file__).resolve().parent
sys.path.extend([str(folder.parent/"classification"), str(folder.parent/"r4_heights")])
from verify_quadratic_109 import GRAM_PAIRS, INTEGRAL, MOMENTS, P, SEPARATOR, frame, ordinary_rows


def columns(groups, h, v):
    rows = ordinary_rows(groups)
    fs = np.array([f for f, _, _ in rows])
    real_chars = np.array([a for _, a, _ in rows])
    imag_chars = np.array([b for _, _, b in rows])
    h, v = np.array(h, dtype=int), np.array(v, dtype=int)
    unit = np.array([1, 0, 0, 0, 0, 0])
    gram = (2*np.outer(h, h) - 2*np.outer(unit, unit)
            + real_chars.T@real_chars + imag_chars.T@imag_chars)
    target = [int(gram[i,l]) for i,l in GRAM_PAIRS]+[1,1,2]
    target += [2*(24*P[i]*(l==0)-2*P[i]*P[l]) for i,l in MOMENTS]
    assert sum(a*b for a,b in zip(SEPARATOR,target)) == -10368
    caps = np.array([isqrt(int(gram[i,i])) for i in INTEGRAL])

    re = np.array(list(product(range(-3,4),range(-12,13),range(-4,5),range(-4,5))))
    im = np.zeros_like(re)
    if groups[-1][0] == -4:
        im[:,2], im[:,3] = re[:,3], -re[:,3]
        re[:,3] = re[:,2]
    supported = np.all(re*re+im*im <= fs*fs,axis=1)
    xconst = (re*(12//fs))@real_chars + (im*(12//fs))@imag_chars
    whole = set()
    for rational, traces in ((True,(1,2,3,4,6,8,12)),(False,range(1,17))):
        for j in traces:
            x = xconst + j*h
            low = x[:,INTEGRAL]
            ok = supported & np.all((low%12==0)&(low>=0)&(low<=12*caps),axis=1)
            if rational:
                n = 24//j
                ok &= np.all((n*re)%fs==0,axis=1)&np.all((n*im)%fs==0,axis=1)
                # Union of both height parities.
                ok &= np.all(x%12==0,axis=1) | np.all((x+6*j*v)%12==0,axis=1)
            else:
                # The common shift on the three exterior coordinates is unknown.
                ok &= ((x[:,3]-x[:,2])%12==0)&((x[:,4]-x[:,2])%12==0)
            ok &= (x[:,0]==0) | ((x[:,0]==12) & rational & (j in (8,2,6)))
            for a,b,w in zip(re[ok],im[ok],x[ok]//12):
                ind = [0]+[int(w[0] and j==k) for k in (8,2,6)]
                y = (j,4*a[0],a[1],3*(a[2]+a[3]))
                g = 0
                for u,t,f in zip(a,b,fs):
                    if u or t: g = gcd(g,int(f))
                # Twice the endpoints of the rationally averaged twist.
                phases = (-2,2)
                if g%2: phases = (-1,2) if g%3==0 else (2,)
                if w[0] or (w[5] and g%2): phases = (2,)
                for z in phases:
                    vec = [int(w[i]*w[l]) for i,l in GRAM_PAIRS]+ind[1:]
                    vec += [int(z*y[i]*y[l]-24*ind[l]*y[i]) for i,l in MOMENTS]
                    whole.add(tuple(vec))
    return whole


all_columns = set()
all_frames = frame.search((3,4,4,12))[1]
assert len(all_frames)==4
for groups,(h,v,shift) in all_frames:
    assert not shift and frame.dot(v,v)==3
    all_columns.update(columns(groups,h,v))
assert len(all_columns)==259
assert min(frame.dot(SEPARATOR,col) for col in all_columns)==0
print("Four frames at all heights and fields: 259 projected columns; min=0, target=-10368.")
