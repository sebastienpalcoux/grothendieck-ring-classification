"""Exact character frames at cubic trace 2324 and the third-indicator obstruction for the self-dual table."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path
import json
import sympy as sp
from verify_quadratic_lowmass import groups

# K=Q(t), t^3=-t^2+2t+1 at its largest real root. Arithmetic uses 1,t,t^2.
ONE=(1,0,0)
ZERO=(0,0,0)
T=(0,1,0)
P=(5,-4,0)                    # 28 / D
BASIS=((-1,-4,-2),(-1,-2,-1),(2,5,2))  # another integral basis with smaller Gram entries


def mul(x,y):
    a,b,c=x
    d,e,f=y
    return (a*d+b*f+c*e-c*f, a*e+b*d+2*(b*f+c*e)-c*f, a*f+b*e+c*d-(b*f+c*e)+3*c*f)


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def scale(x,c):
    return tuple(c*a for a in x)


def conj(x):
    a,b,c=x
    return a-2*b+3*c,-c,b-c


def trace(x):
    return 3*x[0]-x[1]+5*x[2]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def field_value(v):
    return tuple(dot(v,column) for column in zip(*BASIS))


def sign(x):
    if x==ZERO:
        return 0
    lo,hi=Fraction(1246979,10**6),Fraction(1246980,10**6)
    lower=sum(min(a*lo**j,a*hi**j) for j,a in enumerate(x))
    upper=sum(max(a*lo**j,a*hi**j) for j,a in enumerate(x))
    assert lower>0 or upper<0
    return 1 if lower>0 else -1


def candidate_frames():
    t=sp.Symbol('t')
    assert sp.Poly(t**3+t**2-2*t-1,t).count_roots(sp.Rational(1246979,10**6),
                                                sp.Rational(1246980,10**6))==1
    assert mul(P,(364,1008,448))==(28,0,0)
    h_inv=sp.Matrix(3,3,lambda i,j:sp.Rational(trace(mul(P,mul(BASIS[i],BASIS[j]))),28))
    h=h_inv.inv()
    assert h==sp.Matrix([[12,-4,0],[-4,8,-4],[0,-4,8]])
    gaps=[[sp.Rational(trace(mul(b,add(s,scale(P,-1)))),28) for b in BASIS]
          for s in (conj(P),conj(conj(P)))]
    cols=[]
    for v in product(*(range(-isqrt(h[i,i]),1+isqrt(h[i,i])) for i in range(3))):
        x=field_value(v)
        if sign(add(x,(-1,0,0)))<0:
            continue
        if any(sign(add(x,scale(y,z)))<0 for y in (conj(x),conj(conj(x))) for z in (1,-1)):
            continue
        w=sp.Matrix(v)
        length=(w.T*h_inv*w)[0]
        if not 0<length<=1 or (28*length).q!=1:
            continue
        if any((a:=dot(v,q)).q!=1 or a<0 for q in gaps):
            continue
        cols.append(v)
    inds=list(combinations_with_replacement(range(3),2))
    table=[tuple(v[i]*v[j] for i,j in inds) for v in cols]
    u=(1,-2,0);assert field_value(u)==ONE
    residual=tuple(h[i,j]-u[i]*u[j] for i,j in inds)
    def visit(start,budget,rows):
        if len(rows)==5:
            if not any(budget):
                yield (u,)+rows
            return
        for j in range(start,len(cols)):
            rest=tuple(a-b for a,b in zip(budget,table[j]))
            if all(rest[k]>=0 for k in (0,3,5)):
                yield from visit(j,rest,rows+(cols[j],))
    return list(visit(0,residual,()))


from verify_quadratic_lowmass import sphere,fundamental
def restricted(f,m,frame):
    def orth(row):
        return all(dot(row,col)==0 for col in zip(*frame))
    if m==1:
        return [(0,a,()) for _,a,_ in groups(f,1) if orth(a)]
    out=[]
    poss_a=[(2,)+v for v in sphere(2*f-4,5) if min(v)<0 and orth((2,)+v)]
    for d in range(-2*f,2*f+1):
        if not d or 2*f%abs(d) or (d!=1 and not fundamental(d)):continue
        poss_b=[(0,)+v for v in sphere(2*f//abs(d),5)
                if next(x for x in v if x)>0 and orth((0,)+v)]
        for a in poss_a:
            for b in poss_b:
                if dot(a,b)==0 and all((v-d*w)%2==0 for v,w in zip(a,b)):out.append((d,a,b))
    return out

def tensors(frame):
    dimensions=[field_value(x) for x in frame]
    coefficients={ijk:sp.Rational(trace(mul(P,mul(mul(dimensions[ijk[0]],dimensions[ijk[1]]),
                                                   dimensions[ijk[2]]))),28)
                  for ijk in product(range(6),repeat=3)}
    for profile in ((4,28,28),(7,7,28)):
        choices=[]
        for f,m in Counter(profile).items():
            choices.append([(f,g) for g in restricted(f,m,frame) if all(
                dot(row,col)==0 for row in g[1:] if row for col in zip(*frame))])
        for gs in product(*choices):
            rows=[r for _,g in gs for r in g[1:] if r]
            if any(dot(a,b) for i,a in enumerate(rows) for b in rows[i+1:]):
                continue
            constants=[]
            for (i,j,k),value in coefficients.items():
                for f,(delta,a,b) in gs:
                    n=a[i]*a[j]*a[k]
                    if delta:
                        n+=delta*b[i]*b[j]*a[k]+abs(delta)*(b[i]*a[j]+a[i]*b[j])*b[k]
                    value+=sp.Rational(n,4*f if delta else f)
                if value.q!=1 or value<0:
                    break
                constants.append(int(value))
            if len(constants)==216:
                yield gs, constants




def check():
    frames=candidate_frames()
    assert len(frames)==10
    remaining=[(fr,gs,ts) for fr in frames for gs,ts in tensors(fr)]
    assert len(remaining)==2
    assert sorted((gs[1][1][0],max(ts)) for _,gs,ts in remaining)==[(-7,14),(28,14)]
    for fr,gs,table in remaining:
        ds=[field_value(x) for x in fr]
        assert ds==[ONE,(2,8,4),(2,8,4),(1,4,2),(5,14,6),(5,10,4)]
        assert gs[0][1][1]==(1,0,0,-1,1,-1)
        assert gs[1][1][1]==(2,-2,-2,6,2,-2)
        if gs[1][1][0]>0:
            assert table[43]==1
            assert trace(mul(ds[1],add(conj(P),scale(P,-1))))==28*4
    print("Trace 2324 has ten dimension frames and two integral tables. The self-dual table has cubic multiplicity one and third indicator four.")

if __name__=='__main__':
    check()
