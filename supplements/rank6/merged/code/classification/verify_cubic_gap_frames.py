"""Exact character frames and twist obstructions at cubic trace 792."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path
import json
import sympy as sp
from verify_quadratic_lowmass import groups

# K=Q(t), t^3=3t-1 at its largest real root. Arithmetic uses 1,t,t^2.
ONE=(1,0,0)
ZERO=(0,0,0)
T=(0,1,0)
P=(25,-4,-8)                    # 72 / D
BASIS=(ONE,(-1,4,3),(-1,3,2))  # another integral basis with smaller Gram entries


def mul(x,y):
    a,b,c=x
    d,e,f=y
    return (a*d-b*f-c*e, a*e+b*d+3*(b*f+c*e)-c*f, a*f+b*e+c*d+3*c*f)


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def scale(x,c):
    return tuple(c*a for a in x)


def conj(x):
    a,b,c=x
    return a-2*b+4*c,-c,b-c


def trace(x):
    return 3*x[0]+6*x[2]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def field_value(v):
    return tuple(dot(v,column) for column in zip(*BASIS))


def sign(x):
    if x==ZERO:
        return 0
    lo,hi=Fraction(1532088,10**6),Fraction(1532089,10**6)
    lower=sum(min(a*lo**j,a*hi**j) for j,a in enumerate(x))
    upper=sum(max(a*lo**j,a*hi**j) for j,a in enumerate(x))
    assert lower>0 or upper<0
    return 1 if lower>0 else -1


def candidate_frames():
    t=sp.Symbol('t')
    assert sp.Poly(t**3-3*t+1,t).count_roots(sp.Rational(1532088,10**6),
                                                sp.Rational(1532089,10**6))==1
    assert mul(P,(-120,288,192))==(72,0,0)
    h_inv=sp.Matrix(3,3,lambda i,j:sp.Rational(trace(mul(P,mul(BASIS[i],BASIS[j]))),72))
    h=h_inv.inv()
    assert h==sp.Matrix([[8,-8,8],[-8,16,-24],[8,-24,48]])
    gaps=[[sp.Rational(trace(mul(b,add(s,scale(P,-1)))),72) for b in BASIS]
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
        if not 0<length<=1 or (24*length).q!=1:
            continue
        if any((a:=dot(v,q)).q!=1 or a<0 for q in gaps):
            continue
        cols.append(v)
    inds=list(combinations_with_replacement(range(3),2))
    table=[tuple(v[i]*v[j] for i,j in inds) for v in cols]
    residual=tuple(h[i,j]-ONE[i]*ONE[j] for i,j in inds)
    def visit(start,budget,rows):
        if len(rows)==5:
            if not any(budget):
                yield (ONE,)+rows
            return
        for j in range(start,len(cols)):
            rest=tuple(a-b for a,b in zip(budget,table[j]))
            if all(rest[k]>=0 for k in (0,3,5)):
                yield from visit(j,rest,rows+(cols[j],))
    return list(visit(0,residual,()))


def tensors(frame):
    dimensions=[field_value(x) for x in frame]
    coefficients={ijk:sp.Rational(trace(mul(P,mul(mul(dimensions[ijk[0]],dimensions[ijk[1]]),
                                                   dimensions[ijk[2]]))),72)
                  for ijk in product(range(6),repeat=3)}
    for profile in ((3,4,24),(3,6,8),(4,4,8)):
        choices=[]
        for f,m in Counter(profile).items():
            choices.append([(f,g) for g in groups(f,m) if all(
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


def chebyshev():
    vals=[(2,0,0),T]
    for i in range(2,10):
        vals.append(add(mul(T,vals[-1]),scale(vals[-2],-1)))
    assert vals[9]==vals[0]
    return vals


def trace_pairs(flag):
    vals=chebyshev()
    choices=product(range(9),range(4))
    if flag==1:
        choices=[(0,0),(0,2)]
    if flag==2:
        choices=[(0,k) for k in range(4)]
    if flag==3:
        choices=[(0,0)]
    pairs={(scale(vals[j],[1,0,-1,0][k]),scale(vals[2*j%9],[1,-1,1,-1][k]))
           for j,k in choices}
    if flag in (0,2):
        pairs.add((ZERO,ZERO))
    return pairs


def verify_moments(index,ds,w,k,l):
    u=[1,0,0,0,0,-1]
    v=[0]*6
    v[k],v[l]=1,-1
    g=sp.Matrix(6,6,lambda i,j:trace(mul(ds[i],ds[j]))+w[i]*w[j]+2*(u[i]*u[j]+v[i]*v[j]))
    caps=list(map(isqrt,g.diagonal()))
    adj=g.adjugate().tolist()
    det=int(g.det())
    adj=[list(map(int,row)) for row in adj]
    unitq=(P,conj(P),conj(conj(P)),(9,0,0),(18,0,0))
    pairs=list(combinations_with_replacement(range(6),2))
    rays=json.loads(Path(__file__).with_name('cubic_792_rays_'+str(index)+'.json').read_text())
    counts=[0,0]
    for x in product(range(2),*(range(z+1) for z in caps[1:])):
        if dot(x,[dot(row,x) for row in adj])>det:
            continue
        q=mul(P,tuple(dot(x,col) for col in zip(*ds)))
        q1=conj(q)
        q2=conj(q1)
        aq=mul(q1,q2)
        n=mul(q,aq)
        assert n[1:]==(0,0)
        n=n[0]
        if n==0 or any((72*z)%n for z in aq):
            continue
        if x[0] and q not in unitq:
            continue
        if any(z%n for a in (q1,q2) for z in mul(a,aq)):
            continue
        a,b,h=dot(x,u),dot(x,v),dot(x,w)
        if any(s*z%n for s in (36*a,36*b,9*h) for z in aq):
            continue
        if x[0] and q in unitq[:3]:
            rhs=[int(j==0)+sp.Rational(trace(mul(y,add(q,scale(P,-1)))),72) for j,y in enumerate(ds)]
            if list(x)!=rhs:
                continue
        flag=3 if x[0] else 1 if x[5] else 2 if (a or b or h) else 0
        counts[0]+=1
        for t1,t2 in trace_pairs(flag):
            column=[144*x[i]*x[j] for i,j in pairs]
            for z in (mul(q,t1),mul(q,t2)):
                for c in x:
                    column.extend(c*val for val in z)
            for eta,source,weight in ((2*a,(18,0,0),4),(h,(9,0,0),8)):
                if eta:
                    assert t1[1:]==(0,0)
                column.extend(72*z*(eta*t1[0]-2*weight*int(x[0] and q==source)) for z in x)
            assert all(dot(r,column)>=0 for r in rays)
            counts[1]+=1
    assert counts==([329,1213] if index==0 else [336,1263])
    signs=set()
    for sig in product((-1,1),repeat=4):
        val=[1,*sig,1]
        signs.add(tuple(val))
        val[k]=val[l]=0
        signs.add(tuple(val))
    assert len(signs)==20
    for sig in signs:
        target=[144*int(g[i,j]) for i,j in pairs]
        for vec in ((1,0,0,0,0,0),sig):
            for z in vec:
                target.extend((144*z,0,0))
        target.extend([0]*12)
        assert min(dot(r,target) for r in rays)<0
    print("Frame",index,":",counts,"restriction vectors and twist columns;",len(rays),"integer separators.")


def check():
    frames=candidate_frames()
    assert len(frames)==2
    for i,frame in enumerate(frames):
        ds=[field_value(x) for x in frame]
        assert ds[0]==ds[5]==ONE
        tables=list(tensors(frame))
        assert sorted((gs[0][1][0],max(c)) for gs,c in tables)==[(-4,21-6*i),(1,21-6*i)]
        k,l=(2,3) if i==0 else (3,4)
        w=[1,2,-1,-1,0,1] if i==0 else [1,0,2,-1,-1,1]
        for gs,constants in tables:
            assert [a[0] for a in gs]==[4,8]
            (d,a,b)=gs[0][1]
            assert a==(2,0,0,0,0,-2) and b[k]==-b[l] and abs(d)*b[k]*b[k]==4
            assert gs[1][1]==(0,tuple(w),())
            assert any(constants[36*5+6*j+j]==1 for j in range(1,5))
        verify_moments(i,ds,w,k,l)


if __name__ == '__main__':
    check()
