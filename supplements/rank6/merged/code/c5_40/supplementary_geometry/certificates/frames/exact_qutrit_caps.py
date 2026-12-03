"""Exact three-dimensional simplex forced by the fifteen-label caps.

Assume the already forced uniform mixed B/E and V scalar moments.
For each P_i in the V channel, R_j=P_i h Q_j h P_i is positive and
three-dimensional.  Individual last-Q orthogonality determines the
entire trace Gram of the six R_j.  Their centered matrices form a
regular five-simplex in the traceless real symmetric 3x3 matrices.
"""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
from sympy import Matrix,Rational
import sys

ROOT=Path(__file__).resolve().parent
source=ROOT/'forbidden_channel_frames.py'
ns={'__file__':str(source)}
with redirect_stdout(StringIO()):exec(source.read_text().split('results = []')[0],ns)
data=ns['data'];K=ns['K'];one=K.one;zero=K.zero
d=ns['d'];dims=ns['dims'];labels=ns['labels'];Hhat=ns['Hhat'];Hfine=ns['Hfine'];fine=ns['fine']
target=12 if len(sys.argv)>1 and sys.argv[1]=='Q' else 6
other_target=18-target
c,e=data['channel_exponent'][target],data['channel_exponent'][other_target]
ci,ei=labels.index(c),labels.index(e)
f=[(Hhat[a][ei]-K(int(labels[a]==e)))/6 for a in range(5)]
dp=dims[target]
other=zero;scalars={}
for Y in(1,2,3,5):
    blocks=[(m,L)for m,L in data['channels'][Y]if c in L]
    overlaps=[data['overlaps'](L,-1 if Y==1 else 1)for _,L in blocks]
    F=[sum((fa*o[c,a]for fa,a in zip(f,labels)),zero)for o in overlaps]
    if Y!=5:
        rho=overlaps[0][c,e]
        t=rho/9+(2*F[0]+F[1])/3
        other+=dims[Y]/(dp*d)*2*t*t
        scalars[Y]=t
    else:
        rho0,rho1=overlaps[0][c,e],overlaps[1][c,e]
        gamma=(4*rho0+5*rho1)/9
        tau=gamma/2
        fv=(4*F[0]+5*F[1])/9

# U has an actual fifteen-label half twist; all six Q entries give the
# same scalar compression to P_i, since the two families are distinct.
pi,qi=fine.index(target),fine.index(other_target)
tu=Hfine[pi][qi]*Hfine[qi][pi]+sum(
    (f[labels.index(data['channel_exponent'][a])]*Hfine[pi][j]*Hfine[j][pi]
     for j,a in enumerate(fine)),zero)
other+=dims[4]/(dp*d)*tu*tu
scalars[4]=tu
# The pure P_i output has no Q-labelled first-pair channel.
L=data['channels'][target][0][1]
op=data['overlaps'](L,1)
tp=sum((fa*op[c,a]for fa,a in zip(f,labels)),zero)
other+=K(2)*tp*tp/d
scalars[target]=tp

w=dims[5]/(dp*d)
off=-other/w-2*fv*tau-3*fv*fv
diag=2*tau*tau-5*off
radius=diag-tau*tau/3
gap=tau*tau-6*radius
z=K.unit;r=z**6+z**-6-z**12-z**-12
assert tau==(4-r)/9


def quadratic(a):
    def coeff(x):
        v=x.to_list();return[0]*(8-len(v))+[Rational(t)for t in v]
    M=Matrix.hstack(Matrix(coeff(one)),Matrix(coeff(r)))
    A,B=M.gauss_jordan_solve(Matrix(coeff(a)))[0]
    assert a==K(A)+K(B)*r
    return A,B


def positive(a):
    A,B=quadratic(a)
    # Exact sign in the real quadratic embedding sqrt5>0.
    if B>=0:return A>0 or(A<=0 and 5*B*B>A*A)
    return A>0 and A*A>5*B*B


assert positive(tau)and positive(radius)and positive(gap)
assert K(6)*diag+K(30)*off==3*gamma*gamma
for name,a in(('tau',tau),('off_diagonal_Gram',off),('diagonal_Gram',diag),
               ('centered_radius_squared',radius),('positive_definiteness_gap',gap)):
    A,B=quadratic(a)
    print(name,'=',A,'+',B,'sqrt(5)',flush=True)
print('All six centered R_j form a nonzero regular five-simplex in Sym_0(R^3).')
print('tau^2 > 6 radius^2: every R_j is strictly positive definite.')
