"""Additional nonrational trace columns for the discriminant-61 Q=3 line."""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from verify_quadratic_tenth import frame

SEPARATOR = (0,0,3456,-4896,-864,0,0,0,0,-6,201,423,-50,163,-44,-42,369,-80,0)
INTEGRAL = (0,1,5)
GRAM_PAIRS = [(i,j) for i in INTEGRAL for j in INTEGRAL if j<=i]
MOMENTS = [(i,j) for i in range(4) for j in range(i+1)]
P = (1,4,1,6)


def ordinary_rows(gs):
    rows=[]
    for f,(delta,a,b) in zip((3,12,4),gs):
        if delta==0:
            rows.append((f,a,(0,)*6))
        elif delta==1:
            for s in (-1,1):rows.append((f,tuple((i+s*j)//2 for i,j in zip(a,b)),(0,)*6))
        else:
            assert delta==-4
            for s in (-1,1):rows.append((f,tuple(i//2 for i in a),tuple(s*j for j in b)))
    return rows


def check_frame(gs,h,v):
    rows=ordinary_rows(gs)
    e=(1,0,0,0,0,0)
    target=[int(2*h[i]*h[j]-2*e[i]*e[j]+sum(a[i]*a[j]+b[i]*b[j] for _,a,b in rows))
            for i,j in GRAM_PAIRS]
    caps={i:isqrt(target[GRAM_PAIRS.index((i,i))]) for i in INTEGRAL}
    target += [1,1,2]+[2*((24*P[i] if l==0 else 0)-2*P[i]*P[l]) for i,l in MOMENTS]
    assert frame.dot(SEPARATOR,target)==-10368
    columns=set()
    for j in (1,):
        n=24//j
        for n3,n12,r4,s4 in product(range(-3,4),range(-12,13),range(-4,5),range(-4,5)):
            left=((r4,s4),(r4,-s4)) if gs[-1][0]==-4 else ((r4,0),(s4,0))
            vals=((n3,0),(n12,0))+left
            if any((n*a)%f or (n*b)%f or a*a+b*b>f*f for (a,b),(f,_,_) in zip(vals,rows)):
                continue
            # For even k the omitted contribution (k*j/2)v is integral.
            x=tuple(F(j,12)*h[i]+sum(F(a*r[i]+b*s[i],f)
                    for (a,b),(f,r,s) in zip(vals,rows)) for i in range(6))
            if any(x[i].denominator!=1 or not 0<=x[i]<=caps[i] for i in INTEGRAL) or any((x[i]-x[2]).denominator!=1 for i in [3,4]):
                continue
            if x[0] not in (0,1) or (x[0] and j not in (8,2,6)):
                continue
            ind=[0]+[int(x[0] and j==q) for q in (8,2,6)]
            y=(j,4*n3,n12,3*(vals[2][0]+vals[3][0]))
            g=0
            for (a,b),(f,_,_) in zip(vals,rows):
                if a or b:g=gcd(g,f)
            phases={-1,1}
            if g%2:phases={F(-1,2),1} if g%3==0 else {1}
            if x[0] or (x[5]>0 and g%2):phases={1}
            for z in phases:
                col=([int(x[i]*x[l]) for i,l in GRAM_PAIRS]+ind[1:]+
                     [int(2*(z*y[i]*y[l]-12*ind[l]*y[i])) for i,l in MOMENTS])
                columns.add(tuple(col))
    assert min(frame.dot(SEPARATOR,col) for col in columns)==0
    return columns


def check():
    assert all(61*isqrt((t*t-4)//61)**2!=t*t-4 for t in range(3,401))
    assert 3*F(398,402)*F(1,144)>F(1,61) and 2*F(398,402)*F(1,100)>F(1,61)
    union=set()
    cases=0
    for gs,(h,v,shift) in frame.search((3,4,4,12))[1]:
        if shift or frame.dot(v,v)!=3:continue
        union.update(check_frame(gs,h,v))
        cases+=1
    assert cases==4 and len(union)==13
    print("13 possible extra projected columns at nonzero irrational trace; all satisfy the same separator.")

if __name__=="__main__":
    check()
