"""Exact certificate for the quadratic dimension window. Run with Python, NumPy, SymPy and C++17."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, lcm
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

import numpy as np
import sympy as sp

BASE = Path(__file__).resolve().parent
X = sp.Symbol('x')


def matrices(tensor):
    dual = tensor[16:22]
    triples = dict(zip(combinations_with_replacement(range(1,6),3), tensor[22:], strict=True))
    def entry(i,j,k):
        if i==0: return int(j==k)
        if j==0: return int(i==k)
        if k==0: return int(i==dual[j])
        return triples[tuple(sorted((i,j,dual[k])))]
    return [sp.Matrix(6,6,lambda j,k: entry(i,j,k)) for i in range(6)]


def norm(z,c):
    return z[0]**2 - c*z[1]**2


def integral_ratio(z,w,c):
    denominator = norm(w,c)
    trace = 2*(z[0]*w[0]-c*z[1]*w[1])/denominator
    return trace.denominator==1 and (norm(z,c)/denominator).denominator==1


def classify(tensor):
    c,A,H,height = tensor[:4]
    a,b = tensor[4:16:2],tensor[5:16:2]
    dual = tensor[16:22]
    N = matrices(tensor)
    G = sum((M*M.T for M in N),sp.zeros(6))
    factors = G.charpoly(X).as_poly().factor_list()[1]
    codegrees = []
    mass = F(0)
    for polynomial, multiplicity in factors:
        coeff = list(map(int,polynomial.all_coeffs()))
        if len(coeff)==2:
            codegrees.extend([(F(-coeff[1]),F(0))]*multiplicity)
            continue
        if len(coeff)!=3: return 'field'
        disc = coeff[1]**2-4*coeff[2]
        u = isqrt(disc//c)
        if c*u*u!=disc: return 'field'
        if coeff[1]**2 % coeff[2]: return 'd-number'
        mass += multiplicity*F(disc,coeff[2]**2)
        for sign in (-1,1):
            codegrees.extend([(F(-coeff[1],2),F(sign*u,2))]*multiplicity)
    if mass>F(1,c): return 'projection'
    if not any(all(integral_ratio(z,f,c) for f in codegrees) for z in codegrees): return 'induction'
    if all(imag for _,imag in codegrees): return 'three pairs'
    # Only three nonintegral rank-four fusion subcategories can occur at rank six.
    for indices in combinations(range(1,6),3):
        sub=(0,)+indices
        closed=all(dual[i] in sub and all(not N[i][j,k] for j in sub for k in range(6) if k not in sub) for i in sub)
        if not closed or not any(b[i] for i in sub): continue
        dims=sorted((a[i],b[i]) for i in sub)
        golden = c==5 and dims in ([(1,1),(1,1),(2,0),(3,1)],[(1,1),(1,1),(2,0),(2,0)])
        silver = c==8 and dims==[(2,0),(2,0),(2,1),(2,1)]
        if not golden and not silver: return 'rank four'
    invertibles = [i for i in range(6) if (a[i],b[i])==(2,0)]
    if len(invertibles)==3: return 'three invertibles'
    outside={(a[i],b[i]) for i in range(6) if i not in invertibles}
    if len(invertibles)==4 and len(outside)==2: return 'four fixed'
    if len(invertibles)==2 and N[invertibles[1]].trace()==4: return 'two fixed'
    if len(invertibles)==5:
        assert c==5 and A==1620 and H==720 and height==40
        return 'C5+40'
    if (c,A,H,height)==(28,1344,252,14):
        # Match the character table in the separate central-induction obstruction.
        order=(0,1,2,3,5,4)
        assert [(a[i],b[i]) for i in order]==[(2,0),(4,1),(14,2),(14,3),(26,5),(16,3)]
        assert dual==tuple(range(6))
        rows=((1, 0, 0, 1, 0, -1), (1, -1, -1, 0, 0, 1), (1, 2, 0, 0, -1, 1), (1, 1, -1, -2, 2, -1))
        for row in rows:
            v=sp.Matrix([row[order.index(i)] for i in range(6)])
            assert all(N[i]*v==v[i]*v for i in range(6))
        assert [sum(v*v for v in row) for row in rows]==[3,4,7,12]
        return 'trace 1344'
    return 'indicator'


def twist_trace_pairs(c,primes):
    def trace(n,j):
        divisor=gcd(n,j)
        n,j=n//divisor,j//divisor
        phi=int(sp.totient(n))
        rational=F(int(sp.mobius(n)),phi)
        ell=n//c
        irrational=F(int(sp.mobius(ell))*int(sp.kronecker_symbol(c,j*ell)),phi) if n%c==0 and gcd(ell,c)==1 else 0
        return rational,irrational
    outside=[p for p in primes if (2*c)%p]
    scales=(0,1,-F(1,min(outside)-1)) if outside else (0,1)
    limit=2*lcm(c,2)
    return {tuple(tuple(k*z for z in trace(n,j*exponent)) for j in (1,2))
            for n in range(1,limit+1) if limit%n==0 and all(p in primes for p in sp.factorint(n))
            for exponent in range(1,n+1) if gcd(exponent,n)==1 for k in scales}


def verify_indicators(tensor,rays):
    c,A,H,_=tensor[:4]
    a,b=np.array(tensor[4:16:2]),np.array(tensor[5:16:2])
    dual=tensor[16:22]
    J=A*A-c*H*H
    N=matrices(tensor)
    G=sum((M*M.T for M in N),sp.zeros(6))
    determinant=int(G.det()); adj=np.array(G.adjugate(),dtype=np.int64)
    caps=list(map(isqrt,G.diagonal()))
    # Every matrix-vector operation in the finite ellipsoid enumeration fits in signed int64.
    assert max(abs(int(v)) for v in adj.flat)*sum(caps)**2 < 2**63
    combination=sum(((i+1)**2*M for i,M in enumerate(N)),sp.zeros(6))
    sf=next(j for j in range(2,c+1) if c%j==0 and isqrt(c//j)**2*j==c)
    def coefficients(z):
        z=sp.expand(sp.radsimp(z)); zp=z.subs(sp.sqrt(sf),-sp.sqrt(sf))
        parts=sp.simplify((z+zp)/2),sp.simplify((z-zp)/(2*sp.sqrt(c)))
        assert all(v.is_Rational for v in parts)
        return tuple(map(F,parts))
    chars=[]; low=set(); codegrees=[]
    for _,mult,ev in combination.eigenvects():
        assert mult==1
        chi=[sp.simplify(z/ev[0][0]) for z in ev[0]]
        f=sp.simplify(sum(z*sp.conjugate(z) for z in chi))
        codegrees.append(coefficients(f)); low.add(coefficients(1/f))
        if f.is_Integer and all(z.is_real for z in chi):
            parts=[coefficients(z) for z in chi]
            assert all((2*w).denominator==1 for pair in parts for w in pair)
            chars.append((int(f),[int(2*z[0]) for z in parts],[int(2*z[1]) for z in parts]))
    allowed_spherical=[z for z in codegrees if all(integral_ratio(z,f,c) for f in codegrees)]
    assert set(allowed_spherical)=={(F(A,2),F(H,2)),(F(A,2),-F(H,2))}
    primes=list(map(int,sp.factorint(J)))
    rows=[];pairs=list(combinations_with_replacement(range(6),2))
    inner=np.array(list(product(*(range(caps[i]+1) for i in (1,2,3,4)))),dtype=np.int64)
    grid=np.zeros((len(inner),6),dtype=np.int64);grid[:,1:5]=inner
    for unit,last in product(range(2),range(caps[5]+1)):
        grid[:,0]=unit;grid[:,5]=last
        occ=grid[np.sum((grid@adj)*grid,axis=1)<=determinant]
        real=occ@a; radical=occ@b
        for x,n,t in zip(occ,A*real-c*H*radical,A*radical-H*real):
            n,t=int(n),int(t)
            if not(n or t): continue
            common=gcd(n,t,J);n,t,j=n//common,t//common,J//common
            qnorm=n*n-c*t*t
            def integral(u,v,e):
                return (2*j*(u*n-c*v*t))%(e*qnorm)==0 and (j*j*(u*u-c*v*v))%(e*e*qnorm)==0
            if not integral(1,0,1) or not integral(n,-t,j): continue
            evaluations=[(int(x@r),int(x@s),2*f) for f,r,s in chars]
            if any(not integral(u,v,e) for u,v,e in evaluations): continue
            if unit and (F(n,j),F(t,j)) not in low: continue
            support=0
            for u,v,e in evaluations:
                if u or v: support=gcd(support,e//2)
            admissible=[p for p in primes if not support or support%p==0]
            traces=[((1,0),(1,0))] if unit else twist_trace_pairs(c,admissible)
            w=tuple(map(int,x))
            for values in traces:
                col=[w[i]*w[k] for i,k in pairs]
                for u,v in values:
                    s,z=n*u+c*t*v,n*v+t*u
                    for k in w: col.extend((F(k*s,j),F(k*z,j)))
                rows.append(col)
    rays=np.array(rays,dtype=object)
    Xmat=np.array(rows,dtype=object)
    assert min((Xmat@rays.T).flat)>=0
    count=0
    for signs in product((-1,1),repeat=sum(dual[i]==i for i in range(1,6))):
        fs=iter(signs);target=[int(G[i,j]) for i,j in pairs]
        for i in range(6): target.extend((int(i==0),0))
        for i in range(6): target.extend((1 if i==0 else next(fs) if i==dual[i] else 0,0))
        ray=rays[0] if len(rays)==1 else rays[count]
        assert sum(v*k for v,k in zip(target,ray,strict=True))<0
        count+=1
    assert len(rays) in (1,count)
    return len(rows)


def verify_catalogue():
    location=next(parent/'rank6_atlas_crosswalk.json' for parent in BASE.parents if (parent/'rank6_atlas_crosswalk.json').exists())
    data=json.loads(location.read_text()); quadratic=[]
    for group in ('modeled','unresolved'):
        for entry in data[group]:
            matrices=[sp.Matrix(m) for m in entry['N']]
            G=sum((m*m.T for m in matrices),sp.zeros(6))
            factors=G.charpoly(X).as_poly().factor_list()[1]
            intervals=sorted((a,b,f) for f,_ in factors for ((a,b),_) in f.intervals(eps=sp.Rational(1,10**6)))
            lo,hi,p=intervals[-1]
            assert all(b<lo for a,b,f in intervals[:-1])
            if p.degree()==2:quadratic.append((lo,hi,p,group,entry['id'],entry['maximum_multiplicity']))
    assert len(quadratic)==26 and [v[4] for v in quadratic if v[3]=='unresolved']==['R6_4_155']
    largest=max(quadratic,key=lambda q:q[0])
    assert largest[2].as_expr()==X**2-272*X+1088 and largest[5]==max(q[5] for q in quadratic)==6
    print('Catalogue: 25 realized quadratic rings and R6_4_155; the maximum is AH1.',flush=True)


def run():
    certs=[json.loads(p.read_text()) for p in sorted(BASE.glob('rays_*.json'))]
    todo={tuple(item['tensor']):item['rays'] for item in certs}
    focus=sys.argv[1:]==['37']
    with TemporaryDirectory() as wd:
        binary=Path(wd)/'enumerate'
        subprocess.run(['c++','-std=c++17','-O3',str(BASE/'enumerate.cpp'),'-o',str(binary)],check=True)
        intervals=[('303','1200','37','888','144')] if focus else [('303','600'),('600','1200'),('1200','1650')]
        seen=set()
        for bounds in intervals:
            result=subprocess.run([binary,*bounds],capture_output=True,text=True,check=True)
            counts=tuple(map(int,result.stderr.split()))
            if not focus:
                assert counts=={'303':(13795,801,88),'600':(94737,5788,367),'1200':(159914,8256,87)}[bounds[0]]
            else: assert counts[1:]==(8,64)
            classes=Counter()
            for line in result.stdout.splitlines():
                tensor=tuple(map(int,line.split()));reason=classify(tensor);classes[reason]+=1
                if reason=='indicator':
                    assert tensor in todo
                    n=verify_indicators(tensor,todo[tensor]);seen.add(tensor)
                    print(f'Discriminant {tensor[0]}: {n} moment columns.',flush=True)
            print(bounds,counts,dict(classes),flush=True)
        assert seen=={t for t in todo if not focus or t[0]==37}
    if not focus: verify_catalogue()


if __name__=='__main__': run()
