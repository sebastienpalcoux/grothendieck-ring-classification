"""Recompute the cubic unit ratios, formal codegrees and odd-exponent projection tests."""
from fractions import Fraction as F
import subprocess
import tempfile
from pathlib import Path
import sympy as sp

x=sp.Symbol('x')
def shape(a,b,sq,sign):
    mod=sp.Poly(x**3-a*x**2+b*x-1,x,domain=sp.QQ)
    p=lambda a:sp.Poly(a,x,domain=sp.QQ) % mod
    u=p(x)
    v=(p(a-x)+mod.diff().invert(mod).mul_ground(sign*sq)).mul_ground(sp.Rational(1,2))%mod
    w=p(a)-u-v
    def inv(t):return t.invert(mod)
    def trace(t):
        t=t%mod
        return F(3*t.nth(0)+a*t.nth(1)+(a*a-2*b)*t.nth(2))
    def norm(t):return F(mod.resultant(t%mod))
    # q_i=1/(1+u_i+1/u_(i-1)), where u_i=q_(i+1)/q_i.
    z=p(1)+u+inv(w)
    t=inv(z)
    h=trace(t*u*u)
    assert trace(t)==1
    c=norm(z)
    assert trace(z)==3+a+b and c.denominator==1
    variance=(3*trace(t*t)-1)/2
    return (h,int(c),a+b+3,variance,sign,a,b,sq)

def candidates():
    out=[]
    for row in Path(__file__).with_name('units.txt').read_text().splitlines():
        a,b,sq=map(int,row.split())
        for sgn in (-1,1):
            h,c,A,vari,*key=sh=shape(a,b,sq,sgn)
            if h<=F(77,2):out.append(sh)
    return out

def triple(fr):
    for a in range(3,(3/fr).__floor__()+1,2):
        nextmass=fr-F(1,a)
        if nextmass<=0:continue
        for b in range(a,(2/nextmass).__floor__()+1,2):
            last=nextmass-F(1,b)
            if last>0 and last.numerator==1 and last.denominator>=b and last.denominator%2:
                yield a,b,last.denominator

def integral(co):
    return all(x.denominator==1 for x in co)
def divides(h,co):
    A,B,C=co
    return A%h==0 and B%(h*h)==0 and C%(h**3)==0
def realiser(hs,co):
    A,B,C=co
    if all(divides(h,co) for h in hs):return True
    return any(all(h%i==0 for i in hs) and integral([F(h*B,C),F(h*h*A,C),F(h**3,C)]) for h in hs)

def rational_comp(shapes):
    out=[]
    for h,C,A,variance,sign,a,b,sq in shapes:
        for e in (4,6):
            s=F(e-1,h-1)
            if s>=1 or s<F(2,15) or s*s*variance>F(1,7):continue
            co=(A/s,C/s**2,C/s**3)
            if not integral(co):continue
            co=tuple(map(int,co))
            if co[2]%2==0:continue
            if co[0]**3%co[2] or co[1]**3%co[2]**2:continue
            for hs in triple(1-s):
                if realiser(hs,co):
                    out.append((co,hs,e,s,(a,b,sign),variance))
    return out
def dominant_orbits(shapes):
    res=[]
    for h,C,A,variance,*key in shapes:
        if h>11:continue
        for S in sp.divisors(A):
            if C%S**3:continue
            for T in range(S+1,2*S+1):
                s=F(S,T)
                if s.numerator!=S or h*s+(1-s)>6 or variance*s*s>F(1,7):continue
                co=(A/s,C/s**2,C/s**3)
                if not integral(co):continue
                co=tuple(map(int,co))
                if co[2]%2==0 or co[0]**3%co[2] or co[1]**3%co[2]**2:continue
                res.append((s,co,h,variance,*key))
    return res
def double_comp(shapes,dom):
    out=[]
    for s,co,h,var,*k1 in dom:
        w=1-s
        for h2,C,A,var2,*k2 in shapes:
            if s*h+w*h2!=6 or s*s*var+w*w*var2>F(1,7):continue
            c2=(A/w,C/w**2,C/w**3)
            if not integral(c2):continue
            c2=tuple(map(int,c2))
            if c2[2]%2==0 or c2[0]**3%c2[2] or c2[1]**3%c2[2]**2:continue
            out.append((s,co,c2,k1,k2))
    return out

if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as work:
        binary = Path(work) / 'units'
        subprocess.run(['c++','-O2','-std=c++17',str(here/'units.cpp'),'-o',str(binary)],check=True)
        result = subprocess.check_output([str(binary)],text=True)
        assert result == (here/'units.txt').read_text()
        assert len(result.splitlines()) == 157
    shapes = candidates()
    assert len(shapes) == 69
    dom = dominant_orbits(shapes)
    assert len(dom) == 16 and max(d[0] for d in dom) == F(5,7)
    assert double_comp(shapes,dom) == []
    packets = rational_comp(shapes)
    assert len(packets) == 14
    filtered = []
    for co, hs, e, mass, key, variance in packets:
        A, B, C = co
        poly = sp.Poly(x**3-A*x**2+B*x-C,x)
        _, field_disc = sp.polys.numberfields.basis.round_two(poly)
        if C % field_disc == 0 and (e == 6 or len(set(hs)) < 3):
            filtered.append((co,hs))
    assert filtered == [
        ((27,162,243),(9,9,9)),
        ((81,486,729),(5,9,45)), ((81,486,729),(9,9,9)),
        ((585,8450,21125),(5,5,5))]
    print('157 cyclic unit polynomials; 69 oriented shapes; no two-cubic packet.')
    print('One cubic and three rational codegrees:', filtered)
