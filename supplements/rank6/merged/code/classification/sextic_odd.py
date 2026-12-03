"""Norm and trace-dual certificates for odd-norm sextic dimensions in rank six.

Run from any directory in the manuscript archive. The reused sextic_lattice
module constructs the integral bases and their exact trace forms. Only its
integral outputs are used for exclusions.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import sys
import sympy as sp

FIELD_DIRECTORY = next((p / 'sextic_complement' for p in Path(__file__).resolve().parents
                        if (p / 'sextic_complement' / 'sextic_lattice.py').is_file()), None)
if FIELD_DIRECTORY is None:
    raise RuntimeError('The companion sextic_complement directory is required.')
sys.path.insert(0,str(FIELD_DIRECTORY))
from sextic_lattice import field, trace_basis


def upper_sqrt(x):
    """An upper bound for a real square root, accurate to 10^(-8)."""
    x=F(x)
    assert x>=0
    scale=10**8
    return F(1+isqrt((x.numerator*scale**2)//x.denominator),scale)


def candidates():
    table=[(5,[7,9,13,19,31,37,43]),(13,[7,9,13]),(17,[7,9,13]),
           *((a,[7,9]) for a in [29,37,41]),(65,[7,13]),
           *((a,[7]) for a in [53,61,73,85,89,97,101,109])]
    out=[]
    for a,bs in table:
        for b in bs:
            c=lcm(a,b)
            disc=a*b**2*c**2
            conductors=[c,b,a,b,c]
            variance=sum(F(1,q) for q in conductors)
            single=(1-sum(upper_sqrt(F(1,q)) for q in conductors))/6
            m1=(1-upper_sqrt(F(3,c))-upper_sqrt(F(1,b)))/3
            m2=(1-upper_sqrt(F(1,c))-upper_sqrt(F(1,b))-upper_sqrt(F(1,a)))/3
            m3=(1-2*upper_sqrt(F(1,b)))/3
            pairs=[m1,m2,m3,m2,m1]
            # The residue degree of two is the order of the inverse-of-two
            # automorphism used in the indicator bound.
            quadratic=(a%8 in (3,5))
            cubic=pow(2,2 if b==9 else (b-1)//3,b)!=1
            order=(2 if quadratic else 1)*(3 if cubic else 1)
            limit=int(1/single)+1 if single>0 else None
            if order>1:
                m=pairs[6//order-1]
                # If D >= d then m < 2/d + sqrt(5/d). Doubling the endpoint
                # until that inequality fails gives a uniform finite cutoff.
                assert m>0
                d=6
                while m<=F(2,d)+upper_sqrt(F(5,d)):
                    d*=2
                limit=d if limit is None else min(d,limit)
            assert limit is not None
            max_norm=0
            for d in range(6,limit+1):
                if (single>0 and single>F(1,d)) or (order>1 and m>=F(2,d)+upper_sqrt(F(5,d))):
                    continue
                lo,hi=F(1,d+1),F(1,d)
                tail=1-hi
                if tail**2>5*(1+variance)/6: continue
                lower=[lo]+sorted(max(lo,w-hi) for w in pairs)
                for j in range(1,6):
                    basic=(1-upper_sqrt(variance*F(5-j,j+1)))/6
                    conditioned=(tail-upper_sqrt(F(5-j,j)*(5*(1+variance)/6-tail**2)))/5
                    lower[j]=max(lower[j],basic,conditioned)
                if sum(lower)>1: continue
                bound=1/(prod(lower[:-1])*(1-sum(lower[:-1])))
                max_norm=max(max_norm,int(bound))
            for h in range(1,isqrt(max_norm//disc)+1,2):
                n=h*h*disc
                for ell,val in sp.factorint(n).items():
                    e=(2 if a%ell==0 else 1)*(3 if b%ell==0 else 1)
                    if val%(6//e):break
                else:
                    out.append((a,b,h))
    return out


def points(G,t,m,bound):
    """Enumerate integral t-vectors of fixed trace in a rational ellipsoid."""
    U,d=trace_basis(t)
    assert m%d==0
    Q=U.T@G@U
    B=Q[1:,1:]
    b=Q[1:,0]*(m//d)
    center=-B.inv()*b
    remaining=bound-(m//d)**2*Q[0,0]-(b.T*center)[0]
    L,D=B.LDLdecomposition()
    dim=len(center)
    coordinates=[0]*dim
    forms=[]
    for i in range(dim):
        coeffs=[sp.Rational(L[j,i]) for j in range(i,dim)]
        shift=-sum(x*y for x,y in zip(coeffs,center[i:]))
        den=lcm(*[int(v.q) for v in coeffs+[shift]])
        forms.append(([int(v*den)for v in coeffs],int(shift*den),F(D[i,i])/den**2))
    scale=lcm(F(remaining).denominator,*[w.denominator for _,_,w in forms])
    weights=[int(scale*w) for _,_,w in forms]
    U=U.tolist()
    cols=[[int(U[i][j]) for j in range(1,dim+1)] for i in range(dim+1)]
    base=[int(U[i][0])*m//d for i in range(dim+1)]
    def rec(i,left):
        if i<0:
            yield [b+sum(x*y for x,y in zip(c,coordinates))for b,c in zip(base,cols)]
            return
        a,shift,_=forms[i]
        delta=shift+sum(a[k]*coordinates[i+k] for k in range(1,len(a)))
        radius=isqrt(left//weights[i])
        for v in range(-((radius+delta)//a[0]),(radius-delta)//a[0]+1):
            coordinates[i]=v
            yield from rec(i-1,left-weights[i]*(a[0]*v+delta)**2)
    yield from rec(dim-1,int(remaining*scale))


def dual_census(b,h,m):
    """Count possible p up to conjugacy for each composite field (a,b)."""
    a=5
    c=a*b
    norm=a*b*b*c*c*h*h
    one,_,_,gal,mats,_,gram=field(a,b)
    dual=sp.Matrix(gram).inv()
    den=lcm(*[int(x.q)for x in dual]); inverse=(dual*den).tolist();den*=m
    inverse=[[int(x) for x in row] for row in inverse]
    matrices=[list(map(int,row.reshape(-1))) for row in mats]
    bound=sp.Rational(m*m,6)*(1+sp.Rational(2,c)+sp.Rational(2,b)+sp.Rational(1,a))
    target=F(den**6,norm)
    assert target.denominator==1
    cyclic=sp.Matrix(gal)
    seen=set(); counts=[0,0,0]
    for t in points(dual,list(map(int,one)),m,bound):
        counts[0]+=1
        x=tuple(sum(v*s for v,s in zip(row,t))for row in inverse)
        if x in seen: continue
        v=sp.Matrix(x)
        orbit=set()
        for i in range(6):
            orbit.add(tuple(map(int,v)));v=cyclic*v
        seen.update(orbit)
        if len(orbit)<6: continue
        counts[1]+=1
        mult=sp.Matrix(6,6,[sum(x[i]*matrices[i][j] for i in range(6)) for j in range(36)])
        if mult.det(method='domain-ge')==target:
            counts[2]+=1
    return tuple(counts)


if __name__=='__main__':
    pairs=candidates()
    print('field/index triples',pairs,flush=True)
    assert pairs==[(5,7,1),(5,7,7),(5,7,27),(5,9,1),(5,9,3),(13,13,1)]
    for (b,h,m),expected in [((7,1,1),(6,1,1)),((7,7,7),(49782,8297,0)),
                              ((7,27,3),(776,129,0)),((9,1,1),(2,0,0)),
                              ((9,3,3),(856,142,0))]:
        counts=dual_census(b,h,m)
        print('trace-dual census',b,h,counts,flush=True)
        assert counts==expected
