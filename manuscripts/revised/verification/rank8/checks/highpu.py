"""Positive quadratic dimension fields of discriminant at least thirteen.
The parameter j counts the unbounded moving pairs, including D.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, product
from math import isqrt, prod

from threefixed import static_data


def squarefree(a):
    return all(a%(p*p) for p in range(2,isqrt(a)+1))


def fundamental(c):
    return (c%4==1 and squarefree(abs(c)) or
            c%4==0 and c//4%4 in (2,3) and squarefree(abs(c)//4))


@cache
def B(c):
    # Least positive solution of T^2-cy^2=4.
    y=1
    while isqrt(c*y*y+4)**2!=c*y*y+4:y+=1
    t=isqrt(c*y*y+4)
    return next(a for a in range(1,c+1) if c%a==0 and squarefree(a)
                and (t+2)%a==0 and isqrt((t+2)//a)**2==(t+2)//a)


def operators(c):
    if c%2:
        sign=1 if c%8==5 else -1
        return ((0,1,1),(2,sign,2),(4,sign,3))
    return ((2,1,2),(2,-1,2))


def coarse(j,discriminants=range(13,89),lower=4,last=200):
    for c in discriminants:
        if not fundamental(c):continue
        for a,b,h in combinations_with_replacement(range(lower,13),3):
            if b==4:continue
            u=1-Q(1,a)-Q(1,b)-Q(1,h)
            for l in range(h,last+1):
                x=u-Q(1,l)
                if c*x*x>j:break
                fs=(a,b,h,l)
                for vals in static_data(fs):
                    z=tuple(v/f for v,f in zip(vals,fs))
                    q=1-sum(z)
                    if q*q/j+2*sum(s*s for s in z)>1:continue
                    if q*q/x+sum(s*v for s,v in zip(z,vals))>8:continue
                    if any(c*(a0*x+sig*q)**2>j*cap**2 for a0,sig,cap in operators(c)):
                        continue
                    if j==1:
                        L=x*x+sum(Q(2,f*f) for f in fs)
                        if q<max(3*L-1-x,-3+4*x+2*(1-x)**2/(1-L),2*x-1,-2*x):
                            continue
                    yield c,fs,vals


def fields(fs):
    # After removal of four sixes and of three or more fives,
    # a repeated codegree has at most one quadratic pair.
    options=[]
    for f in sorted(set(fs)):
        if fs.count(f)==1:continue
        assert f in (5,6,7,8,9,10) and (fs.count(f)==2 or f in (6,7,8))
        d=[(f,a) for a in range(-f,f+1) if abs(a)>=3 and fundamental(a)
           and 2*f%abs(a)==0 and (a>0 or f%abs(a)==0)]
        # A cubic orbit can occur here only at seven.
        if fs.count(f)==3 and f==7:d.append((f,49))
        options.append([None]+d)
    for v in product(*options):
        w=tuple(t for t in v if t is not None)
        imag=[f//(-d) for f,d in w if d<0]
        if len(imag)==1 and isqrt(imag[0])**2!=imag[0]:continue
        yield w


def reduced():
    for c,fs,vals in coarse(2):
        if fs.count(5)>=3:continue
        if fs==(6,)*4:
            assert (c,vals) in ((13,(2,)*4),(17,(1,)*4))
            continue
        for w in fields(fs):
            n=prod(fs)*prod(abs(d) for f,d in w)
            if isqrt(n)**2==n or isqrt(n*B(c))**2==n*B(c):
                yield c,fs,vals,w


def five_cases():
    # Remaining entries for a single rational five with 2 or 1
    # other rational or conjugate fives.
    for l,a,b,d,z in product(range(-4,6),repeat=5):
        if 2+(l-2)**2+a*a+b*b+2*z*z+d*d>9:continue
        if a+b+d+2*z!=3-l or (a-l)%5:continue
        if not (b-l)%5:yield (3,l,a,b,d,z)
        if not b and not d:yield (2,l,a,z)


def run():
    for j in (1,2):
        data=list(coarse(j))
        print("High discriminant, unbounded moving pairs:",j,len(data))
        if j==1:print(sorted(set((c,f) for c,f,v in data)))
        print("Multiplicities:",sorted(set((a,f.count(a)) for c,f,v in data
                                           for a in f if f.count(a)>1)))
    data=list(reduced())
    for c in sorted(set(z[0] for z in data)):
        # A star records the codegree with a conjugate pair over Q(sqrt 5).
        line=[]
        for C,f,v,w in data:
            if C!=c:continue
            assert not w or len(w)==1 and w[0][1]==5
            line.append(".".join(str(a) for a in f)+("*"+str(w[0][0]) if w else ""))
            if c in (21,24):assert v[0]==2
            if (c,f)==(13,(4,6,6,13)):assert v[1]==2
        print(c,*sorted(set(line)))
    print("Rational five:",sorted(five_cases()))


if __name__=="__main__":
    run()
