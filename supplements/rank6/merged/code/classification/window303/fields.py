"""Complete the FP dimension and d-number tests for the projected fusion matrices."""
from itertools import combinations_with_replacement
import sympy as sp

def reason(key):
    m,*rest=key
    s=(1,*rest[:4]);entries=rest[4:]
    Y,T=sp.symbols('y T')
    M=sp.zeros(6);M[5,5]=m
    for (i,j),k in zip(combinations_with_replacement(range(1,5),2),entries):
        M[i,j]=M[j,i]=k
    for i,k in enumerate(s):M[5,i]=M[i,5]=k
    factors=M.charpoly(Y).as_poly().factor_list()[1]
    intervals=[(lo,hi,p)for p,_ in factors for (lo,hi),_ in p.intervals(eps=sp.Rational(1,10**7))]
    lo,hi,p=max(intervals,key=lambda z:z[0])
    assert all(b<lo for a,b,f in intervals if a!=lo)
    if p.degree()==3 and not sp.integer_nthroot(p.discriminant(),2)[1]:
        return 'nonabelian dimension field'
    if p.degree()>2 and not p.galois_group()[0].is_abelian:
        return 'nonabelian dimension field'
    A=sp.eye(5)*Y-M[:5,:5]
    denom=sp.Poly(A.det(),Y).invert(p)
    v=[sp.Poly(z,Y)*denom%p for z in A.adjugate()*M[:5,5]*Y]+[sp.Poly(Y,Y)%p]
    assert v[0].as_expr()==1
    D=sum((z*z for z in v),sp.Poly(0,Y))%p
    f=sp.Poly(sp.resultant(p.as_expr(),T-D.as_expr(),Y),T).sqf_part().monic()
    if any(a.q!=1 for z in v for a in sp.Poly(sp.resultant(p.as_expr(),T-z.as_expr(),Y),T).monic().all_coeffs()):
        return 'nonintegral simple dimension'
    if f.degree()==1:return 'weakly integral'
    if any(a.q!=1 for a in f.all_coeffs()) or any(int(a)**f.degree()%abs(int(f.TC()))**j for j,a in enumerate(f.all_coeffs()[1:],1)):
        return 'global dimension is not a d-number'
    return (s,tuple(entries),p.as_expr(),f.as_expr(),[z.as_expr() for z in v])

