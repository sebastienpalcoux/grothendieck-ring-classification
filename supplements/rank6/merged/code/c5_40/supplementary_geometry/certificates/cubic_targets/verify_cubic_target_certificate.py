"""Verify the exact28 cubic targets without numerical or pickle inputs.

Input: exact_cubic_targets.json, whose same-type A/B coefficients are
extracted from the separately certified balanced affine mean.
Dependencies: Python and SymPy only.  No NumPy, solver, old numerical
certificate, or large intermediate is used by this verifier.
"""
from pathlib import Path
from functools import lru_cache
import json
import sympy as sp
from sympy.polys.agca.extensions import MonogenicFiniteExtension

p=Path(__file__).with_name('exact_cubic_targets.json')
data=json.loads(p.read_text())
K=sp.QQ.cyclotomic_field(60);z=K.unit;q=z**12;xi=z**10;ii=z**15
r5=q+q**-1-q**2-q**-2;r3=z**5+z**-5
ss=r3*(z**6-z**-6)/(ii*(z**6+z**-6))
X=-(1+ss)/2
E=MonogenicFiniteExtension(sp.Poly.from_list([K.one,-X,K.one],gens=sp.Symbol('u'),domain=K))
u=E.generator;lift=lambda a:E.convert(a,K)

def decK(values):
    out=K.zero
    for n,d in values:out=out*z+K(sp.Rational(n,d))
    return out

def decE(values):
    out=E.zero
    for value in values:out=out*u+lift(decK(value))
    return out

@lru_cache(None)
def barK(a):
    out=K.zero
    for cc in a.to_list():out=out/z+K(cc)
    return out

@lru_cache(None)
def bar(a):
    out=E.zero
    for cc in a.rep.to_list():out=out/u+lift(barK(cc))
    return out

got=[]
for j in range(4):
    aa=[decE(a)for a in data['same_type_A'][j]]
    bb=[decE(a)for a in data['same_type_B'][j]]
    target=[[lift(q**((-h*k)%5))*(aa[k]*aa[h]+aa[k]*bb[h]+bb[k]*aa[h])
             for k in range(5)]for h in range(5)]
    cj=xi if j<2 else xi**-1
    tau=[[sum((lift(q**((2*(h-s)*(k-t))%5))*target[h][k]
                     for h in range(5)for k in range(5)),E.zero)/lift(5*ii*cj)
          for t in range(5)]for s in range(5)]
    for s in range(5):
        for t in range(5):
            assert tau[s][t]==bar(tau[s][t])
            assert tau[s][t]==tau[t][s]==tau[-s%5][(t-s)%5]
    row=[]
    for orb,encoded in zip(data['orbits'],data['targets'][j]):
        expected=decE(encoded)
        assert all(tau[s][t]==expected for s,t in orb)
        row.append(expected)
    got.append(row)

a=(u-u**-1)/lift(ii)
assert ss**2==15-6*r5
assert a**2==lift((3*r5-ss)/2)
L0=lift(r3*(-33+14*r5)/180)
Lm=L0-lift(r3*ss*(4+r5)/540);Lp=L0+lift(r3*ss*(4+r5)/540)
A=lift((5-2*r5-ss)/180);Bc=lift((5-r5+(r5-1)*ss)/360)
base=[lift(2*r3*(r5-2)/15),Lm+a*A,Lp+a*Bc,Lp-a*Bc,Lm-a*A,
      lift(r3*((2-r5)/30-ss/270)),lift(r3*((2-r5)/30+ss/270))]
for j,(sign,perm)in enumerate(data['type_permutations_from_type0']):
    assert got[j]==[sign*base[k]for k in perm]
weighted=sum((len(orb)*base[j]for j,orb in enumerate(data['orbits'])),E.zero)
assert weighted==lift(-(5-2*r5)/r3)
print('PASS: all28 target identities, reality, S3 orbits, compact radicals, and zero-frequency sum are exact.')
print('Scope: targets derived from the certified affine mean; no categorification or pentagon solution is asserted.')
