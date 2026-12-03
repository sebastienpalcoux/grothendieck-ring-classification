import sympy as s
import numpy as np
import pickle,sys
from paths import cache_file
from fractions import Fraction as F
def meta(m):
 f,g,coeff,basis={
 48960:(2,5,[-1284,-336,1932,528],[['-1/4','-5/4','3/2',0],['-2/3','-1/6','11/12','-7/12'],['-3/4','5/4',-2,'-1/2'],['-1/6','1/3','-7/12','-1/12']]),
 63104:(2,17,[-9912,'-26912/15',1352,'3664/15'],[['-49/4',-4,'37/4','-25/4'],['-137/60','-5/12','28/15','-41/60'],['7/4','1/2','-5/4','3/4'],['19/60','1/12','-7/30','7/60']]),
 69600:(2,3,[-350,-130,3550,1130],[['-1/2','-1/2','-1/4','-1/4'],['-1/2',1,'7/4','1/4'],['3/2','7/2','-7/4','-3/4'],['1/2',1,'-3/4','-1/4']])}[m]
 U=s.Matrix([[0,0,0,-(f-g)**2],[1,0,0,0],[0,1,0,2*(f+g)],[0,0,1,0]])
 I=s.eye(4);rf=(U+(f-g)*U.inv())/2;rg=U-rf
 def el(v):return sum((s.Rational(w)*U**i for i,w in enumerate(v)),s.zeros(4))
 raw=s.Matrix.hstack(*(v[:,0] for v in (I,rf,rg,rf*rg)));inv=raw.inv();bb=inv*s.Matrix(basis)
 p=tuple(inv*el(coeff).inv()[:,0])
 for vs,a,b,d,mu,ten in pickle.load(open(cache_file(f'qt{m}_rings.pkl'),'rb')):
    ds=[tuple(bb*s.Matrix(v)) for v in vs]
    yield f,g,p,ds,a,b,d,mu,ten
