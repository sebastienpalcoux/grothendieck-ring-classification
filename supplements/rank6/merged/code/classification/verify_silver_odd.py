"""Exact small-parameter checks for the two-pair conductor-eight theorem."""
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
import sys

for root in [Path(__file__).resolve().parent, Path(__file__).resolve().parents[1] / "classification"]:
    if (root / "verify_quadratic_lowmass.py").is_file():
        sys.path.insert(0, str(root))
        break
from verify_quadratic_lowmass import bezout, det, dot, groups, move, normalize, perms

def radical_vectors(r, t, norm):
    """Slice the intersection of an integer sphere and two hyperplanes."""
    i,j = next((i,j) for i,j in combinations(range(1,6),2) if r[i]*t[j]!=r[j]*t[i])
    k,l,m = [p for p in range(1,6) if p not in (i,j)]
    den = r[i]*t[j]-r[j]*t[i]
    v = [0]*6
    for x in range(-isqrt(norm),isqrt(norm)+1):
        for y in range(-isqrt(norm-x*x),isqrt(norm-x*x)+1):
            remain = norm-x*x-y*y
            for z in range(-isqrt(remain),isqrt(remain)+1):
                a,b = (-(s[k]*x+s[l]*y+s[m]*z) for s in (r,t))
                u,w = a*t[j]-b*r[j], b*r[i]-a*t[i]
                if u%den or w%den or u*u+w*w!=(remain-z*z)*den**2:
                    continue
                v[i],v[j],v[k],v[l],v[m] = u//den,w//den,x,y,z
                yield tuple(v)

def affine_check(disc,r,t,h,v,k,b,alpha):
    """The unstarred three-point tensor plus an unspecified multiple of v cubed."""
    n = dot(v,v)
    m = dot(b,b)
    def base(i,j,l):
        a = Fraction(r[i]*r[j]*r[l]+disc*(t[i]*t[j]*r[l]+r[i]*t[j]*t[l]+t[i]*r[j]*t[l]),16)
        for C,B,den,trace in ((h,v,n,0),(k,b,m,2*alpha)):
            a += C[i]*C[j]*C[l]/4
            a += (C[i]*B[j]*B[l]+C[j]*B[i]*B[l]+C[l]*B[i]*B[j]+trace*B[i]*B[j]*B[l])/den
        return a
    z = bezout(v)
    terms = [(i,j,l) for i,j,l in product(range(6),repeat=3) if z[i]*z[j]*z[l]]
    coeff = -sum(z[i]*z[j]*z[l]*base(i,j,l) for i,j,l in terms) % 1
    for i,j,l in product(range(6),repeat=3):
        step = v[i]*v[j]*v[l]
        val = base(i,j,l)+coeff*step
        if val.denominator!=1 or (step==0 and val<0):
            return False
    return True

def check(bexp,p,q):
    # (1+sqrt(2))**bexp = p+q*sqrt(2), bexp odd.
    alpha = Fraction(p,q)
    shapes = {min(move(g,P) for P in perms) for g in groups(4,2)}
    counts = Counter()
    for disc,r,t in sorted(shapes):
        for b in radical_vectors(r,t,4*q*q):
            ranges = []
            for z in b[1:]:
                center = alpha*z
                low = center.numerator//center.denominator
                ranges.append([m for m in range(low-1,low+3) if (m-center)**2<=3])
            for tail in product(*ranges):
                c = (1,)+tail
                if dot(c,b)!=4*p*q or dot(c,c)!=8*q*q or dot(r,c) or dot(t,c):
                    continue
                counts['frames'] += 1
                rows = [a[1:] for a in (r,t,c,b)]
                minors = (0,)+tuple((-1)**j*det([a[:j]+a[j+1:] for a in rows]) for j in range(5))
                v = normalize(tuple(x//reduce(gcd,minors) for x in minors))
                if min(v)<0:
                    continue
                n = dot(v,v)
                if isqrt(n)**2!=n:
                    continue
                k = tuple(C-alpha*B for C,B in zip(c,b))
                h = tuple(4*(i==0)-r[i]-k[i] for i in range(6))
                inv = [i for i in range(6) if v[i]==0]
                if any(h[i]!=1 or b[i] or abs(c[i])!=1 for i in inv) or len(inv)>2:
                    continue
                if bexp==3 and any(5*V*V<=n for V in v if V):
                    continue
                counts['frames before tensor test'] += 1
                if not affine_check(disc,r,t,h,v,k,b,alpha):
                    continue
                counts['survivors'] += 1
                assert n==4 and sorted(zip(h,v))==[(-1,1),(0,1),(0,1),(1,0),(1,0),(1,1)]
                # At b=1 both unique exterior dimensions have Hom(1,X^3)=nu3(X).
                if bexp==1:
                    for i in range(6):
                        if not v[i] or abs(h[i])!=1:
                            continue
                        short = Fraction(r[i]**3+3*disc*r[i]*t[i]**2,16)
                        C = short + (h[i]**3+3*h[i]*v[i]**2+k[i]**3+3*k[i]*b[i]**2+2*alpha*b[i]**3)/4
                        assert C==Fraction(b[i],2)
    assert counts=={'frames':208 if bexp==1 else 528,'frames before tensor test':10,'survivors':8}
    print('b =',bexp,dict(counts))

if __name__=='__main__':
    check(1,1,1)
    check(3,7,5)

def census():
    import json
    import sympy as sp
    root=Path(__file__).resolve().parents[1]
    tables=json.loads((root/'rank6_atlas_crosswalk.json').read_text())
    z=sp.Symbol('z')
    kept=[]
    for ring in tables['modeled']+tables['unresolved']:
        ns=list(map(sp.Matrix,ring['N']))
        c=sum((a*a.T for a in ns),sp.zeros(6))
        factors=c.charpoly(z).as_poly().factor_list()[1]
        irrat=[(f,n) for f,n in factors if f.degree()>1]
        if sum(n for _,n in irrat)!=2 or any(f.degree()!=2 or sp.sqrt(f.discriminant()/8).is_rational is not True for f,n in irrat):
            continue
        kept.append(ring['id'])
        assert ring['maximum_multiplicity']==2
        assert c.charpoly(z).as_expr()==sp.expand((z-4)**2*(z*z-32*z+128)**2)
    assert kept==['R6_2_94']
    print('Unique census ring with two conductor-eight pairs:',kept[0])

if __name__=='__main__':
    census()
