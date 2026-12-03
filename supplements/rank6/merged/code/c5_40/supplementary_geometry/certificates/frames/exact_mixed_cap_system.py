"""Exact rank-six mixed cap system on seven real variables.

The variables are the B,E+,E- cross norms, the two V diagonal cross
norms, and the real/imaginary parts of a rescaled V off-diagonal Gram.
This proves the mixed affine coefficient (1+sqrt(5))/6 and the uniform
V values needed by the endpoint and qutrit theorems.
"""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
import exact_mixed_endpoint_coefficient as m

ROOT=Path(__file__).resolve().parent
source=ROOT/'forbidden_channel_frames.py'
n={'__file__':str(source)}
with redirect_stdout(StringIO()):exec(source.read_text().split('results = []')[0],n)
K=m.K;E=m.E;one=K.one;zero=K.zero;z=m.z;r=m.sqrt5
lift=m.lift;trace=m.trace;labels=tuple(m.data['all_exponents']);c,e=-10,10
d=m.data['d'];dp=m.data['dimension'][6]
bar=n['conjugate'];Hhat=n['Hhat']


def km(A):return DomainMatrix.from_list_flat([a for row in A for a in row],(len(A),len(A[0])),K)
def outer(a,b):return km([[x*y for y in b]for x in a])
def adj(A):return km([[bar(A.rep.getitem(j,i))for j in range(A.shape[0])]for i in range(A.shape[1])])
def base(a):
    p=a.rep.to_list()
    assert len(p)<=1, 'The irreducible spectral Gram must descend to Q(zeta30).'
    return p[0]if p else zero


# Exact spectral-projector Gram for each B/E large braid constituent.
# In the scalar packet c has rank1 and e rank2.  The extra small
# constituent has no c channel, so the mixed trace selects only the
# common large constituent and introduces no multiplicity factor.
Ci=m.I*E.zero
for a in(-3,3,-10,10):Ci+=m.spectral(a)*lift(z**-a)
Gs=[]
for charge in(0,1,2):
    B=Ci*m.hs[charge]*Ci
    spectral=[]
    for a in labels:
        if a==15:spectral.append(m.I*E.zero);continue
        P=m.I
        for b in(-3,3,-10,10):
            if b!=a:P=(P*(B-m.I*lift(z**b)))*lift(one/(z**a-z**b))
        assert m.eq(P*P,P)
        spectral.append(P)
    assert m.eq(sum(spectral,m.I*E.zero),m.I)
    G=km([[base(trace(m.Pc*A*m.Pe*B))for B in spectral]for A in spectral])
    assert(G-adj(G)).is_zero_matrix
    Gs.append(G)
print('Exact B/E spectral Gram matrices descended to Q(zeta30).',flush=True)

# U and V have explicit real half-twist corners.  The V10 bridge vector
# is sqrt(2)/3 times beta1; absorb this factor into its cross-Gram variable.
ci,ei=labels.index(c),labels.index(e)
betaU=[Hhat[ei][j]*Hhat[j][ci]for j in range(5)]
ov=m.data['overlaps'](m.data['full'],1)
square=ov[-3,c]*ov[-3,e]
t=sp.Symbol('t')
factors=sp.Poly.from_list([one,zero,-square],gens=t,domain=K).factor_list()[1]
assert len(factors)==2 and all(f.degree()==1 for f,_ in factors)
uv=-factors[0][0].rep.to_list()[-1]
if not m.data['positive'](uv):uv=-uv
assert uv*uv==square and m.data['positive'](uv)
cb=(15-7*r)/6
beta0=[uv,-uv,cb,-cb,zero]
beta1=[zero,zero,-one,one,zero]
eta=z-z**-1
assert bar(eta)==-eta

# Certify the V bridge vectors against actual exact braid matrices.
# Use the unnormalized half-twist h=iH, h^2=-I, in a diagonal gauge
# with h_{j,a}=1 for j!=a.  This removes all unnecessary square roots.
t2,u2,v2=ov[-3,3],ov[-3,c],ov[-3,e]
it=(z**3-z**-3)/r
iA=(r-2)*it
iB=(3*r-5)*(z**5-z**-5)/6
iw=-(3-r)*(z**5-z**-5)/6
h4=km([[iA,-t2,-u2,-v2],
       [one,-iA,-uv*it/t2,uv*it/t2],
       [one,-it*uv/u2,iB,iw*uv/u2],
       [one,it*uv/v2,iw*uv/v2,-iB]])
h2=km([[-(z**5-z**-5)/3,-K(2)/3],
       [one,(z**5-z**-5)/3]])
for h,spec in((h4,(-3,3,c,e)),(h2,(c,e))):
    nn=len(spec);I=DomainMatrix.eye(nn,K).to_dense()
    A=km([[z**spec[i]if i==j else zero for j in range(nn)]for i in range(nn)])
    Ai=km([[z**-spec[i]if i==j else zero for j in range(nn)]for i in range(nn)])
    B=Ai*h*Ai
    assert(h*h+I).is_zero_matrix
    assert(A*B*A-B*A*B).is_zero_matrix
derived=[-h4.rep.getitem(3,j)*h4.rep.getitem(j,2)*uv/u2 for j in range(4)]+[zero]
assert derived==beta0
P2=[km([[one if i==j==a else zero for j in range(2)]for i in range(2)])for a in range(2)]
B2=[-(h2*P*h2)for P in P2]
for i in range(2):
    for j in range(2):
        G=P2[0]*B2[i]*P2[1]*B2[j]
        assert sum((G.rep.getitem(k,k)for k in range(2)),zero)==K(2)/9*beta1[i+2]*beta1[j+2]

G0=outer(betaU,betaU)*(one/(36*dp))
cols=[G*(m.data['dimension'][Y]/(dp*d))for Y,G in zip((1,2,3),Gs)]
w=m.data['dimension'][5]/(dp*d)
cols.extend([outer(beta0,beta0)*w,outer(beta1,beta1)*(2*w/9),
             (outer(beta0,beta1)+outer(beta1,beta0))*w,
             (outer(beta0,beta1)-outer(beta1,beta0))*(eta*w)])
H=km(Hhat)
A=km([[z**labels[i]if i==j else zero for j in range(5)]for i in range(5)])
R=H*A*H
def residual(G):return adj(R)*G*R-G
raw=[residual(G).to_list_flat()for G in cols]
b=[-a for a in residual(G0).to_list_flat()]
rows=[];rhs=[]
for i in range(25):
    for part in(0,1):
        realpart=lambda a:(a+bar(a))/2 if part==0 else(a-bar(a))/(2*eta)
        row=[realpart(a[i])for a in raw]
        assert all(bar(a)==a for a in row)
        rows.append(row);rhs.append(realpart(b[i]))
M=km(rows)
uniform=[K(2)/9]*4+[K(5)/18,zero,zero]
for row,b in zip(rows,rhs):assert sum((a*x for a,x in zip(row,uniform)),zero)==b
assert M.rank()==6
null=M.nullspace().to_list()
assert len(null)==1 and null[0][0]
v=[a/null[0][0]for a in null[0]]
lam=(one+r)/6
assert v[0]==one and v[1]==v[2]==-lam
assert v[3]==(5+2*r)/27 and v[4]==(5-r)/27
assert v[5]*v[5]==(30+10*r)/6561 and v[6]==zero
row_pivots=list(M.transpose().rref()[1])
column_pivots=list(M.rref()[1])
assert len(row_pivots)==len(column_pivots)==6
minor=M.extract(row_pivots,column_pivots).det()
assert minor
def encode(a):
    coefficients=list(reversed(a.to_list()))
    return[str(x)for x in coefficients]+['0']*(8-len(coefficients))
report=dict(passed=True,field='Q[z]/(z^8+z^7-z^5-z^4-z^3+z+1)',
            coefficient_order='ascending powers 1,z,...,z^7; z=exp(2pi i/30)',
            rank=6,variables=['h_B','h_E+','h_E-','V00','V11','rescaled_cross_real','rescaled_cross_imag'],
            matrix=[[encode(a)for a in row]for row in rows],rhs=[encode(a)for a in rhs],
            particular=[encode(a)for a in uniform],null_vector=[encode(a)for a in v],
            minor_rows=row_pivots,minor_columns=column_pivots,minor_determinant=encode(minor))
Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
print('Exact real rank:6; augmented rank:6; one free mixed parameter.',flush=True)
print('h_E+ = h_E- = 2/9 - (1+sqrt5)/6 * (h_B-2/9).',flush=True)
print('V00 = 2/9 + (5+2sqrt5)/27 * (h_B-2/9).',flush=True)
print('V11 = 5/18 + (5-sqrt5)/27 * (h_B-2/9).',flush=True)
print('The imaginary cross variable is zero; the real cross variable vanishes when h_B=2/9.',flush=True)
